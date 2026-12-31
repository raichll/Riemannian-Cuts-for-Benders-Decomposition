using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
using System.Text.Json;
using System.Text.Json.Nodes;
using ILOG.Concert;
using ILOG.CPLEX;
using Exception = System.Exception;

namespace DBD
{
    static class NdrRun
    {
        static void Save(string p, object v) => File.WriteAllText(p, JsonSerializer.Serialize(v, new JsonSerializerOptions { WriteIndented = true }));
        public class Settings
        {
            public string id { get; set; } = "Lp_paper";
            public string method { get; set; } = "Lp";
            public string Scale { get; set; } = "Mean";
            public bool ReSol { get; set; } = true;
            public int HMax { get; set; } = 5;
            public int CPBMax { get; set; } = 1;
            public int fractionalDepth { get; set; } = 5;
            public double WFS { get; set; } = .1;
            public double GCW { get; set; } = .1;
            public bool TSKP { get; set; } = true;
            public bool TSPOC { get; set; } = false;
            public double maxCond { get; set; } = 1000;
        }

        static ParameterSet Params(Settings s, Generic.Instance a, double limit)
        {
            if (s.method != "Lp" && s.method != "RNm-D")
                throw new Exception("Only Lp and normalized diagonal RNm-D authorized");
            var p = FlcapPaperConfig.Create(s.method, "paper_text");
            p.Tlim = limit;
            p.CY = a.CY.ToArray();
            p.Scale = Enum.Parse<Scale>(s.Scale);
            p.InPOC = p.Scale == Scale.Mean || p.Scale == Scale.Max;
            p.ReSol = s.ReSol;
            p.HMax = s.HMax;
            p.CPBMax = s.CPBMax;
            p.WFS = s.WFS;
            p.GCW = s.GCW;
            p.TSKP = s.TSKP;
            p.TSPOC = s.TSPOC;
            p.RiemannMaxCond = s.maxCond;
            p.RiemannLambda = 1;
            p.NormalizeRiemannHistoryNormals = true;
            p.RiemannViolationScale = 0;
            p.SSize = a.K;
            if (p.CPBMax < 1 || p.CPBMax > p.HMax || a.K != 1)
                throw new Exception("Invalid candidate budget or block count");
            return p;
        }

        static double TinyValue(double[] y)
        {
            using var c = new Cplex();
            c.SetOut(null);
            c.SetParam(Cplex.Param.Threads, 1);
            var from = new[]
            {
                0,
                1,
                0,
                2
            };
            var to = new[]
            {
                1,
                2,
                2,
                0
            };
            var variable = new[]
            {
                1.0,
                1.0,
                4.0,
                1.0
            };
            var fixedCost = new[]
            {
                3.0,
                3.0,
                2.0,
                2.0
            };
            var x = c.NumVarArray(4, 0, double.MaxValue);
            var obj = c.LinearNumExpr();
            for (int j = 0; j < 4; j++)
            {
                c.AddLe(x[j], Math.Min(8 * y[j], 5 * y[j]));
                obj.AddTerm(variable[j], x[j]);
            }

            for (int i = 0; i < 3; i++)
            {
                var e = c.LinearNumExpr();
                for (int j = 0; j < 4; j++)
                {
                    if (from[j] == i)
                        e.AddTerm(1, x[j]);
                    if (to[j] == i)
                        e.AddTerm(-1, x[j]);
                }

                c.AddEq(e, i == 0 ? 5 : i == 2 ? -5 : 0);
            }

            c.AddMinimize(obj);
            if (!c.Solve() || c.GetStatus() != Cplex.Status.Optimal)
                return double.PositiveInfinity;
            return c.ObjValue + y.Zip(fixedCost, (v, f) => v * f).Sum();
        }

        static int SelfTest(string data, string output)
        {
            BoundsTests.Run();
            double best = double.PositiveInfinity;
            int feasible = 0;
            for (int mask = 0; mask < 16; mask++)
            {
                var y = Enumerable.Range(0, 4).Select(i => (double)((mask >> i) & 1)).ToArray();
                double q = TinyValue(y);
                if (double.IsFinite(q))
                {
                    best = Math.Min(best, q);
                    feasible++;
                }
            }

            var checks = new List<object>();
            foreach (string method in new[]
            {
                "Lp",
                "RNm-D"
            }

            )
            {
                var a = Generic.Instance.ReadND(data, true, 1, true, true, 1);
                if (a == null || a.CY == null)
                    throw new Exception("Tiny model failed");
                var s = new Settings
                {
                    method = method
                };
                var p = Params(s, a, 20);
                var z = BBC.Solve(a, p, 5);
                var y = z.Y.Select(v => Math.Round(v)).ToArray();
                double q = TinyValue(y);
                if (z.ValidationStatus != "Validated" || Math.Abs(q - best) > 1e-6 || Math.Abs(z.ObjectiveValue - best) > 1e-6 || z.BestBound > best + 1e-6 || z.Gap > .001)
                    throw new Exception("Tiny exhaustive NDR validation failed");
                checks.Add(new { method, objective = z.ObjectiveValue, best, physical = q, z.Time, z.Gap });
            }

            Save(Path.Combine(output, "self_test.json"), new { passed = true, integer_vectors_enumerated = 16, feasible_vectors = feasible, checks });
            return 0;
        }

        public static int Main(string[] args)
        {
            string output = Path.GetFullPath(args[^1]);
            Directory.CreateDirectory(output);
            try
            {
                if (args[0] == "self-test")
                    return SelfTest(args[1], output);
                if (args.Length != 5 || (args[0] != "run" && args[0] != "config-only"))
                    throw new Exception("run|config-only DATA CONFIG LIMIT OUTPUT");
                var s = JsonSerializer.Deserialize<Settings>(File.ReadAllText(args[2]));
                double limit = double.Parse(args[3], System.Globalization.CultureInfo.InvariantCulture);
                var a = Generic.Instance.ReadND(args[1], true, 1, true, true, 1);
                if (a == null || a.CY == null)
                    throw new Exception("Original reference-point construction failed");
                var p = Params(s, a, limit);
                using (var c = new Cplex())
                {
                    c.SetOut(null);
                    MechanismAudit.ActualRandomSeed = c.GetParam(Cplex.Param.RandomSeed);
                }

                var cfg = JsonSerializer.SerializeToNode(p).AsObject();
                cfg["method"] = s.method;
                cfg["SR"] = "GPL";
                cfg["variables"] = a.BV.Length;
                cfg["blocks"] = a.K;
                cfg["fractionalDepth"] = s.fractionalDepth;
                cfg["threads"] = 1;
                cfg["randomSeed"] = MechanismAudit.ActualRandomSeed;
                cfg["configuration_id"] = s.id;
                cfg["problem"] = "NDR";
                File.WriteAllText(Path.Combine(output, "effective_config.json"), cfg.ToJsonString(new JsonSerializerOptions { WriteIndented = true }));
                Save(Path.Combine(output, "instance.json"), new { a.Name, n = a.BV.Length, m = a.CV.Length, K = a.K, core = a.CY });
                if (args[0] == "config-only")
                    return 0;
                MechanismAudit.Start(a.Name, s.method, p);
                if (s.method == "RNm-D")
                    MechanismAudit.Emit("metric_initial", new { dimension = a.BV.Length + 1, identity = true, lambda = 1 });
                var sol = BBC.Solve(a, p, s.fractionalDepth);
                MechanismAudit.Finish(sol);
                StopPolicy.Finish(output);
                Save(Path.Combine(output, "solution.json"), new { sol.Time, sol.ValidationStatus, sol.HitTimeLimit, sol.MasterObjectiveValue, sol.ValidationGap, sol.Y, sol.E, Objective = MechanismAudit.Finite(sol.ObjectiveValue), Gap = MechanismAudit.Finite(sol.Gap), Bound = MechanismAudit.Finite(sol.BestBound) });
                if (sol.ValidationStatus != "Validated" && sol.ValidationStatus != "NoIncumbent")
                    throw new Exception("Final solver validation failed");
                return 0;
            }
            catch (Exception e)
            {
                Save(Path.Combine(output, "failure.json"), new { error = e.ToString() });
                Console.Error.WriteLine(e);
                return 1;
            }
        }
    }
}
