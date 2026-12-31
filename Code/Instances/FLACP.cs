using System;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Nodes;
using ILOG.Concert;
using ILOG.CPLEX;
using Exception = System.Exception;

namespace DBD
{
    static class TuneRun
    {
        static void Save(string path, object value) => File.WriteAllText(path, JsonSerializer.Serialize(value, new JsonSerializerOptions { WriteIndented = true }));
        public class Settings
        {
            public string id { get; set; } = "paper_match";
            public string Scale { get; set; } = "Mean";
            public bool ReSol { get; set; } = true;
            public int HMax { get; set; } = 10;
            public int CPBMax { get; set; } = 1;
            public int fractionalDepth { get; set; } = 5;
            public double WFS { get; set; } = .1;
            public double GCW { get; set; } = .1;
            public bool TSKP { get; set; } = true;
            public bool TSPOC { get; set; } = false;
            public double maxCond { get; set; } = 1000;
        }

        static Settings settings = new Settings();
        static ParameterSet Params(string method, Generic.Instance a, double limit)
        {
            if (method != "RNm-D")
                throw new Exception("Only normalized diagonal RNm-D authorized");
            var p = FlcapPaperConfig.Create("RNm-D", "paper_text");
            p.Tlim = limit;
            p.CY = a.CY.ToArray();
            p.Scale = Enum.Parse<Scale>(settings.Scale);
            p.ReSol = settings.ReSol;
            p.HMax = settings.HMax;
            p.CPBMax = settings.CPBMax;
            p.WFS = settings.WFS;
            p.GCW = settings.GCW;
            p.TSKP = settings.TSKP;
            p.TSPOC = settings.TSPOC;
            p.RiemannMaxCond = settings.maxCond;
            p.NormalizeRiemannHistoryNormals = true;
            p.RiemannViolationScale = 0;
            p.RiemannLambda = 1;
            if (p.CPBMax < 1 || p.CPBMax > p.HMax)
                throw new Exception("Invalid GPA/cut budget");
            return p;
        }

        static double Independent(FL.Instance f, double[] y)
        {
            using var c = new Cplex();
            c.SetOut(null);
            c.SetParam(Cplex.Param.Threads, 1);
            var obj = c.LinearNumExpr();
            var rows = f.I.Select(_ => c.LinearNumExpr()).ToArray();
            foreach (int j in f.J)
            {
                var cap = c.LinearNumExpr();
                foreach (int i in f.I)
                {
                    var x = c.NumVar(0, double.MaxValue);
                    obj.AddTerm(f.C[j][i] / f.D[i], x);
                    rows[i].AddTerm(1, x);
                    cap.AddTerm(1, x);
                }

                c.AddLe(cap, f.S[j] * y[j]);
            }

            foreach (int i in f.I)
                c.AddEq(rows[i], f.D[i]);
            c.AddMinimize(obj);
            if (!c.Solve() || c.GetStatus() != Cplex.Status.Optimal)
                return double.PositiveInfinity;
            return c.ObjValue + y.Zip(f.F, (v, cost) => v * cost).Sum();
        }

        static int SelfTest(string output)
        {
            BoundsTests.Run();
            var raw = new FL.Instance
            {
                J = new[]
                {
                    0,
                    1,
                    2
                },
                I = new[]
                {
                    0,
                    1
                },
                F = new[]
                {
                    7.0,
                    8,
                    9
                },
                S = new[]
                {
                    8.0,
                    10,
                    13
                },
                D = new[]
                {
                    6.0,
                    7
                },
                C = new[]
                {
                    new[]
                    {
                        12.0,
                        35
                    },
                    new[]
                    {
                        24.0,
                        14
                    },
                    new[]
                    {
                        18.0,
                        28
                    }
                },
                Name = "flcap_tiny"
            };
            double best = double.PositiveInfinity;
            int count = 0;
            for (int mask = 1; mask < 8; mask++)
            {
                var y = Enumerable.Range(0, 3).Select(k => (double)((mask >> k) & 1)).ToArray();
                best = Math.Min(best, Independent(raw, y));
                count++;
            }

            var checks = new System.Collections.Generic.List<object>();
            foreach (string method in new[]
            {
                "RNm-D"
            }

            )
            {
                var a = Generic.Instance.ConvertFromFL(raw, 1);
                var p = Params(method, a, 5);
                var s = BBC.Solve(a, p, settings.fractionalDepth);
                double exact = s.Y == null ? double.PositiveInfinity : Independent(raw, s.Y);
                if (s.ValidationStatus != "Validated" || Math.Abs(exact - best) > 1e-6 || Math.Abs(s.ObjectiveValue - best) > 1e-6 || s.BestBound > best + 1e-6 || s.Gap > .0010001)
                    throw new Exception("Tiny exhaustive regression failed: " + method);
                checks.Add(new { method, s.Time, s.ValidationStatus, objective = s.ObjectiveValue, bound = s.BestBound, independent = exact, enumeratedOptimum = best });
            }

            Save(Path.Combine(output, "self_test.json"), new { passed = true, integer_vectors_enumerated = count, checks });
            return 0;
        }

        public static int Main(string[] args)
        {
            string output = Path.GetFullPath(args[^1]);
            Directory.CreateDirectory(output);
            try
            {
                if (args[0] == "self-test")
                    return SelfTest(output);
                if (args.Length != 5 || args[0] != "run" && args[0] != "config-only")
                    throw new Exception("Usage: run|config-only DATA METHOD LIMIT OUTPUT");
                settings = JsonSerializer.Deserialize<Settings>(File.ReadAllText(args[2]));
                string method = "RNm-D";
                double limit = double.Parse(args[3], System.Globalization.CultureInfo.InvariantCulture);
                var raw = FL.Instance.Read(args[1], false);
                var a = Generic.Instance.ConvertFromFL(raw, 1);
                var p = Params(method, a, limit);
                using (var c = new Cplex())
                {
                    c.SetOut(null);
                    MechanismAudit.ActualRandomSeed = c.GetParam(Cplex.Param.RandomSeed);
                }

                var cfg = JsonSerializer.SerializeToNode(p).AsObject();
                cfg["method"] = method;
                cfg["SR"] = "GPL";
                cfg["variables"] = a.BV.Length;
                cfg["blocks"] = a.K;
                cfg["fractionalDepth"] = settings.fractionalDepth;
                cfg["threads"] = 1;
                cfg["randomSeed"] = MechanismAudit.ActualRandomSeed;
                cfg["configuration_id"] = settings.id;
                cfg["interpretation"] = "user_authorized_RNmD_parameter_tuning";
                File.WriteAllText(Path.Combine(output, "effective_config.json"), cfg.ToJsonString(new JsonSerializerOptions { WriteIndented = true }));
                Save(Path.Combine(output, "instance.json"), new { a.Name, n = a.BV.Length, m = a.CV.Length, K = a.K });
                if (args[0] == "config-only")
                    return 0;
                MechanismAudit.Start(a.Name, method, p);
                var s = BBC.Solve(a, p, settings.fractionalDepth);
                MechanismAudit.Finish(s);
                StopPolicy.Finish(output);
                Save(Path.Combine(output, "solution.json"), new { s.Time, s.ValidationStatus, s.HitTimeLimit, s.MasterObjectiveValue, s.ValidationGap, s.Y, s.E, Objective = MechanismAudit.Finite(s.ObjectiveValue), Gap = MechanismAudit.Finite(s.Gap), Bound = MechanismAudit.Finite(s.BestBound) });
                if (s.ValidationStatus != "Validated" && s.ValidationStatus != "NoIncumbent")
                    throw new Exception("Final validation failed: " + s.ValidationStatus);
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
