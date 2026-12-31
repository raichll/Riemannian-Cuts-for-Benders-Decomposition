namespace DBD
{
    using System;
    using System.IO;
    using System.Linq;
    using System.Text.Json;
    using System.Text.Json.Serialization;
    using ILOG.CPLEX;

    // Preparation entry point only: no branch-and-bound or cut generation is invoked.
    static class FlcapPaperConfig
    {
        internal static ParameterSet Create(string method, string interpretation)
        {
            if (method != "Lp" && method != "RNm-D" && method != "QRNm-D" && method != "RNm-D-Raw")
                throw new ArgumentException(method);
            if (interpretation != "paper_text" && interpretation != "author_code")
                throw new ArgumentException(interpretation);
            var ct = method == "Lp" ? CT.Lp : method == "QRNm-D" ? CT.QRiemannNorm : CT.RiemannNorm;
            // Exact mapping of original Main.cs RunBBC_FLP -> __RunBBC for SR.GPL,
            // with paper_text selecting the one deepest cut described in Section 5.1.3.
            var p = new ParameterSet
            {
                CT = ct,
                SR = SR.GPL,
                Tlim = 3600,
                Conv = .001,
                p = 2,
                HMax = 10,
                CPBMax = interpretation == "paper_text" ? 1 : -1,
                Slim = false,
                FCB = true,
                AddNu = true,
                InPOC = true,
                ReOpt = true,
                W0 = 1,
                SIIO = false,
                ST = ST.Multi,
                TauBased = false,
                Scale = Scale.Mean,
                NT = 1,
                GCW = .1,
                WFS = .1,
                GSw = .001,
                ComFeas = false,
                SSize = 1,
                PurgeLazy = false,
                SSP = 1,
                RooNI = 5,
                RooG = 5e-4,
                ReSol = true,
                TSKP = true,
                TSVI1 = true,
                TSVI2 = true,
                TSPOC = false,
                FNorm = true,
                PassFeas = true,
                CompInf = false,
                ExactLazyCheck = false
            };
            // Provisional custom-method template, separate from the published baseline.
            if (method != "Lp")
            {
                p.DiagRiemann = p.DirectDiagonalRiemann = true;
                p.NormalizeRiemannHistoryNormals = method != "RNm-D-Raw";
                p.RiemannLambda = 1;
                p.RiemannMaxCond = 1000;
            }

            return p;
        }

        public static int Main(string[] args)
        {
            if (args.Length != 4 || args[0] != "config-only")
                throw new ArgumentException("Preparation only: config-only METHOD INTERPRETATION OUTPUT");
            var p = Create(args[1], args[2]);
            Directory.CreateDirectory(args[3]);
            using var c = new Cplex();
            c.SetOut(null);
            var o = new
            {
                method = args[1],
                interpretation = args[2],
                formal_execution_enabled = false,
                parameters = p,
                fractionalSeparationDepth = 5,
                afterSolverCutLoop = true,
                violationTolerance = 1e-6,
                masterThreads = 1,
                randomSeedPolicy = "CPLEX default; original author code does not override RandomSeed",
                installedCplexDefaultRandomSeed = c.GetParam(Cplex.Param.RandomSeed),
                initialReferencePointPolicy = "original Generic.Instance.ConvertFromFL(...,1).CY; no custom substitution",
                customMethodParametersProvisional = args[1] != "Lp",
                safetyPolicy = "Independent original-capacity transportation LP must validate each final incumbent and bound; no accepted invalid results"
            };
            var j = new JsonSerializerOptions
            {
                WriteIndented = true
            };
            j.Converters.Add(new JsonStringEnumConverter());
            File.WriteAllText(Path.Combine(args[3], "effective_config.json"), JsonSerializer.Serialize(o, j));
            return 0;
        }
    }
}

#if FLACP_Lp
namespace DBD
{
    using System;
    using System.IO;
    using System.Linq;
    using System.Text.Json;
    using System.Text.Json.Nodes;
    using ILOG.Concert;
    using ILOG.CPLEX;
    using Exception = System.Exception;

    static class FlcapPaperRun
    {
        static void Save(string path, object value) => File.WriteAllText(path, JsonSerializer.Serialize(value, new JsonSerializerOptions { WriteIndented = true }));
        static ParameterSet Params(string method, Generic.Instance a, double limit)
        {
            if (method != "Lp")
                throw new Exception("Only Lp authorized");
            var p = FlcapPaperConfig.Create(method, "paper_text");
            p.Tlim = limit;
            p.CY = a.CY.ToArray();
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
                "Lp"
            }

            )
            {
                var a = Generic.Instance.ConvertFromFL(raw, 1);
                var p = Params(method, a, 5);
                var s = BBC.Solve(a, p, 5);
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
                string method = args[2];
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
                cfg["fractionalDepth"] = 5;
                cfg["threads"] = 1;
                cfg["randomSeed"] = MechanismAudit.ActualRandomSeed;
                cfg["interpretation"] = "paper_text_with_user_3600sec";
                File.WriteAllText(Path.Combine(output, "effective_config.json"), cfg.ToJsonString(new JsonSerializerOptions { WriteIndented = true }));
                Save(Path.Combine(output, "instance.json"), new { a.Name, n = a.BV.Length, m = a.CV.Length, K = a.K });
                if (args[0] == "config-only")
                    return 0;
                MechanismAudit.Start(a.Name, method, p);
                var s = BBC.Solve(a, p, 5);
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
#endif
