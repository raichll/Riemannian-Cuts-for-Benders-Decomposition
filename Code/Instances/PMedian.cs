namespace DBD
{
    using System;
    using System.IO;
    using System.Linq;
    using System.Text.Json;
    using System.Collections.Generic;
    using ILOG.Concert;
    using ILOG.CPLEX;
    using Exception = System.Exception;

    static class OrlibRun
    {
        public class Data
        {
            public string name { get; set; }
            public string family { get; set; }
            public int n { get; set; }
            public int p { get; set; }
            public double[] fixed_cost { get; set; }
            public double[][] cost { get; set; }
            public double optimum { get; set; }
        }

        static readonly JsonSerializerOptions J = new()
        {
            WriteIndented = true,
            IncludeFields = true
        };
        static void Save(string p, object o) => File.WriteAllText(p, JsonSerializer.Serialize(o, J));
        static Generic.Instance Build(Data d)
        {
            var fl = new FL.Instance
            {
                J = Enumerable.Range(0, d.n).ToArray(),
                I = Enumerable.Range(0, d.cost[0].Length).ToArray(),
                F = d.fixed_cost,
                S = Enumerable.Repeat(1e9, d.n).ToArray(),
                D = Enumerable.Repeat(1.0, d.cost[0].Length).ToArray(),
                C = d.cost,
                Name = d.name
            };
            var a = SingleUflp.Build(fl);
            a.D = new Mat(d.family == "PMED" ? 2 : 1, d.n);
            a.D.SetRow(0, 1);
            a.d = d.family == "PMED" ? new[]
            {
                (double)d.p,
                -d.p
            }

            : new[]
            {
                1.0
            };
            if (d.family == "PMED")
                a.D.SetRow(1, -1);
            a.CY = Enumerable.Repeat(d.family == "PMED" ? (double)d.p / d.n : 0.5, d.n).ToArray();
            return a;
        }

        static double Independent(Data d, double[] y)
        {
            if (y == null || y.Length != d.n || y.Any(v => !double.IsFinite(v) || v < -1e-6 || v > 1 + 1e-6 || Math.Abs(v - Math.Round(v)) > 1e-5))
                throw new Exception("Nonbinary final opening vector");
            var open = Enumerable.Range(0, d.n).Where(j => y[j] > .5).ToArray();
            if (open.Length < 1 || d.family == "PMED" && open.Length != d.p)
                throw new Exception("Cardinality violated");
            return open.Sum(j => d.fixed_cost[j]) + Enumerable.Range(0, d.cost[0].Length).Sum(i => open.Min(j => d.cost[j][i]));
        }

        static int SelfTest(string output)
        {
            var d = new Data
            {
                name = "cardinality_tiny",
                family = "PMED",
                n = 4,
                p = 2,
                fixed_cost = new double[4],
                cost = new[]
                {
                    new[]
                    {
                        0.0,
                        3.0,
                        7.0,
                        6.0
                    },
                    new[]
                    {
                        3.0,
                        0.0,
                        4.0,
                        5.0
                    },
                    new[]
                    {
                        7.0,
                        4.0,
                        0.0,
                        2.0
                    },
                    new[]
                    {
                        6.0,
                        5.0,
                        2.0,
                        0.0
                    }
                }
            };
            var a = Build(d);
            int checks = 0;
            foreach (double scale in new[]
            {
                1.0,
                7.0
            }

            )
            {
                a.UpdateObj(scale);
                foreach (var y in new[]
                {
                    new[]
                    {
                        .5,
                        .5,
                        .5,
                        .5
                    },
                    new[]
                    {
                        1.0,
                        1.0,
                        0.0,
                        0.0
                    },
                    new[]
                    {
                        0.0,
                        0.0,
                        1.0,
                        1.0
                    },
                    new[]
                    {
                        .2,
                        .4,
                        .6,
                        .8
                    }
                }

                )
                {
                    var cut = SingleUflp.Separate(a, y, 1, out double oracle);
                    using var lp = new Cplex();
                    lp.SetOut(null);
                    lp.SetParam(Cplex.Param.Threads, 1);
                    var obj = lp.LinearNumExpr();
                    for (int i = 0; i < 4; i++)
                    {
                        var row = lp.LinearNumExpr();
                        for (int j = 0; j < 4; j++)
                        {
                            var x = lp.NumVar(0, y[j]);
                            row.AddTerm(1, x);
                            obj.AddTerm(d.cost[j][i] / scale, x);
                        }

                        lp.AddEq(row, 1);
                    }

                    lp.AddMinimize(obj);
                    if (!lp.Solve() || lp.GetStatus() != Cplex.Status.Optimal || Math.Abs(lp.ObjValue - oracle) > 1e-8)
                        throw new Exception("Fractional oracle/independent LP mismatch");
                    for (int j = 0; j < 4; j++)
                        for (int k = j + 1; k < 4; k++)
                        {
                            var z = new double[4];
                            z[j] = z[k] = 1;
                            double val = Independent(d, z) / scale;
                            if (cut.RHS - cut.LHS(z, val) > 1e-8)
                                throw new Exception("Invalid supporting cut");
                            checks++;
                        }
                }
            }

            Save(Path.Combine(output, "adapter_self_test.json"), new { passed = true, independent_LP_points = 8, integer_cut_checks = checks });
            return 0;
        }

        public static int Main(string[] args)
        {
#if PMedian_Baselines
            if (args.Length == 4 && args[0] == "config-only")
            {
                var config = PmedianBaselineConfig.Load(args[1], args[2], 3600);
                Directory.CreateDirectory(args[3]);
                File.WriteAllText(Path.Combine(args[3], "effective_parameters.json"), JsonSerializer.Serialize(config, PmedianBaselineConfig.Options));
                File.WriteAllText(Path.Combine(args[3], "CONFIG_ONLY.json"), "{\"solver_started\":false,\"data_loaded\":false,\"preflight_started\":false}");
                return 0;
            }

#endif
            string output = Path.GetFullPath(args[^1]);
            Directory.CreateDirectory(output);
            try
            {
                if (args[0] == "self-test")
                    return SelfTest(output);
                var d = JsonSerializer.Deserialize<Data>(File.ReadAllText(args[0]));
                string name = args[1];
                double limit = double.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture);
                var a = Build(d);
                CT ct = name == "QRNm-D" ? CT.QRiemannNorm : name.StartsWith("RNm-D") ? CT.RiemannNorm : Enum.Parse<CT>(name);
#if PMedian_Baselines
                var p = PmedianBaselineConfig.Load(name, Path.Combine(AppContext.BaseDirectory, "configurations"), limit, a);
                File.WriteAllText(Path.Combine(output, "effective_parameters.json"), JsonSerializer.Serialize(p, PmedianBaselineConfig.Options));
#else
                var p = Program_UFLP.ConfigureParams(ct, a);
                ExperimentParameterProfiles.Apply(ExperimentProblem.UFLP, ct, p, 0, 1);
                p.SR = ct == CT.C ? SR.Generic : ct == CT.MIS ? SR.PrS : ct == CT.CW || ct == CT.MW ? SR.PrLS : SR.GPL;
                p.Tlim = limit;
                p.Conv = .001;
                p.HMax = 10;
                p.CPBMax = 10;
                p.SSize = 1;
                p.Scale = Scale.Mean;
                p.ReSol = false;
                p.ExactLazyCheck = true;
                p.WFS = 0;
                p.RooNI = 0;
                p.RooG = 0;
                p.GCW = .1;
                p.TSKP = false;
                if (ct == CT.CW)
                {
                    p.TauBased = true;
                    p.FCB = false;
                }

                if (name.Contains("Nm-D"))
                {
                    p.DiagRiemann = p.DirectDiagonalRiemann = true;
                    p.NormalizeRiemannHistoryNormals = name != "RNm-D-Raw";
                    p.RiemannLambda = 1;
                    p.RiemannMaxCond = 1000;
                }

#endif
                Save(Path.Combine(output, "effective_config.json"), new { d.name, d.family, d.n, d.p, method = name, route = p.SR.ToString(), scale = p.Scale.ToString(), p.ReSol, p.ExactLazyCheck, p.HMax, p.CPBMax, p.RiemannLambda, p.RiemannMaxCond, p.NormalizeRiemannHistoryNormals, p.DirectDiagonalRiemann, p.TauBased, p.FCB, p.TSKP, p.WFS, p.RooNI, p.RooG, p.Tlim, p.Conv, normalizationP = p.p, threads = 1, seed = 20260930, fractionalDepth = 0, blocks = a.K, cardinality = d.family == "PMED" ? "exactly p" : "at least one" });
                MechanismAudit.Start(a.Name, name, p);
                var s = BBC.Solve(a, p, 0);
                MechanismAudit.Finish(s);
                StopPolicy.Finish(output);
                double? independent = null;
                if (s.Y != null)
                {
                    independent = Independent(d, s.Y);
                    if (Math.Abs(independent.Value - s.ObjectiveValue) > 1e-6 * (1 + Math.Abs(independent.Value)))
                        throw new Exception("Independent assignment objective mismatch");
                    if (independent.Value < d.optimum - 1e-6 * (1 + Math.Abs(d.optimum)))
                        throw new Exception("Objective below published optimum");
                }

                Save(Path.Combine(output, "solution.json"), new { s.Time, s.ValidationStatus, s.HitTimeLimit, s.MasterObjectiveValue, s.ValidationGap, s.Y, s.E, Objective = MechanismAudit.Finite(s.ObjectiveValue), Gap = MechanismAudit.Finite(s.Gap), Bound = MechanismAudit.Finite(s.BestBound), independentObjective = independent, publishedOptimum = d.optimum });
                return 0;
            }
            catch (Exception ex)
            {
                Save(Path.Combine(output, "failure.json"), new { error = ex.ToString() });
                Console.Error.WriteLine(ex);
                return 1;
            }
        }
    }
}

#if PMedian_Baselines
namespace DBD
{
    using System;
    using System.IO;
    using System.Text.Json;
    using System.Text.Json.Serialization;

    static class PmedianBaselineConfig
    {
        public static readonly JsonSerializerOptions Options = new()
        {
            WriteIndented = true,
            Converters =
            {
                new JsonStringEnumConverter()
            }
        };
        public static ParameterSet Load(string method, string directory, double limit, Generic.Instance instance = null)
        {
            if (method != "C" && method != "MIS" && method != "CW" && method != "MW")
                throw new ArgumentException("Only the four reviewed baselines are supported.");
            using var doc = JsonDocument.Parse(File.ReadAllText(Path.Combine(directory, method + ".json")));
            if (doc.RootElement.GetProperty("method").GetString() != method)
                throw new Exception("Method/configuration mismatch");
            var raw = doc.RootElement.GetProperty("parameters");
            foreach (var field in raw.EnumerateObject())
                if (typeof(ParameterSet).GetProperty(field.Name) == null)
                    throw new Exception("Unknown parameter " + field.Name);
            var p = JsonSerializer.Deserialize<ParameterSet>(raw.GetRawText(), Options);
            if (p.CT.ToString() != method || p.Tlim != 3600 || p.Conv != .001 || p.HMax != 10 || p.CPBMax != 10 || p.ReSol || !p.ExactLazyCheck || p.TSKP || p.WFS != 0 || p.RooNI != 0 || p.RooG != 0 || p.GCW != .1)
                throw new Exception("Reviewed common controls mismatch");
            if (limit != 10 && limit != 3600)
                throw new ArgumentException("Only excluded ten-second preflight or reviewed formal budget allowed.");
            p.Tlim = limit;
            if (instance != null)
            {
                if (instance.K != 1)
                    throw new Exception("Expected one recourse block");
                p.CY = (double[])instance.CY.Clone();
            }

            return p;
        }
    }
}
#endif
