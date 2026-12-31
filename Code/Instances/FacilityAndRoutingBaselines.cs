using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
using System.Text.Json;
using ILOG.Concert;
using ILOG.CPLEX;
using Exception = System.Exception;

namespace DBD
{
    static class VerificationRun
    {
        static readonly JsonSerializerOptions J = new JsonSerializerOptions
        {
            WriteIndented = true,
            IncludeFields = true
        };
        static void Save(string f, object x) => File.WriteAllText(f, JsonSerializer.Serialize(x, J));
        static Generic.Instance Load(string problem, string data)
        {
            string id = Environment.GetEnvironmentVariable("DBD_TEST_INSTANCE");
            switch (problem)
            {
                case "FLCAP":
                    return Generic.Instance.ConvertFromFL(FL.Instance.Read(Path.Combine(data, "FLCAP", id ?? "cap61"), false), 1);
                case "NDR":
                    return Generic.Instance.ReadND(Path.Combine(data, "NDR", id ?? "r03.1.dow"), true, 1, true, true, 1);
                default:
                    throw new Exception(problem);
            }
        }

        static ParameterSet Params(string name, CT ct, Generic.Instance a)
        {
            ParameterSet p = name switch
            {
                "FLCAP" => Program_FLCAP.ConfigureCutParameters(ct, a),
                "NDR" => Program_NDR.ConfigureParams(ct, SR.GPL, a),
                _ => throw new ArgumentException(name)};
            ExperimentParameterProfiles.Apply(Enum.Parse<ExperimentProblem>(name), ct, p, 0, 1);
            if (ct == CT.RiemannNorm)
                p.DiagRiemann = p.DirectDiagonalRiemann = p.NormalizeRiemannHistoryNormals = true;
#if FLACP_C
            p.SR = (ct == CT.C || ct == CT.MIS || ct == CT.CW || ct == CT.MW) ? SR.Generic : SR.GPL;
#else
            p.SR = ct == CT.C ? SR.Generic : ct == CT.MIS ? SR.PrS : (ct == CT.CW || ct == CT.MW) ? SR.PrLS : SR.GPL;
            if (ct == CT.CW || ct == CT.MW)
                p.ReSol = false;
#endif
            if (ct == CT.CW)
            {
                p.TauBased = true;
                p.FCB = false;
            }

            if (ct == CT.C || ct == CT.MIS || ct == CT.CW || ct == CT.MW)
                p.ExactLazyCheck = true;
            return p;
        }

        class CutResult
        {
            public double objective, V, S, CW, MWP, pi0, seconds;
            public string status;
            public double[] normal;
            public double rhs;
        }

        static object Native(string problem, Generic.Instance a, int k, double[] y, double q, bool cw)
        {
            CT ct = cw ? CT.CW : CT.MW;
            var config = Params(problem, ct, a);
            var sp = new Generic.Benders.SP(a, k, ct, 2, config.CompInf, config.FCB, cw, false, config.W0);
            sp.Inty = a.CY.ToArray();
            sp.Intq = q;
            double fy = a.Blocks[k].f == null ? 0 : a.Blocks[k].f.Select((x, j) => x * a.CY[j]).Sum();
            sp.Intqf = q + fy;
            var ss = sp.Separate(y, 0, double.NaN, false, out var yp);
            double v = ss.Pi.Select((x, i) => x * (a.Blocks[k].b[i] - (a.Blocks[k].B.Rows[i] == null ? 0 : a.Blocks[k].B.Rows[i].NonZeroEntries.Select((j, t) => a.Blocks[k].B.Rows[i].Values[t] * y[j]).Sum()))).Sum();
            double s = ss.Pi0 * 1.1 * q - ss.Pi.Select((x, i) => x * (a.Blocks[k].b[i] - (a.Blocks[k].B.Rows[i] == null ? 0 : a.Blocks[k].B.Rows[i].NonZeroEntries.Select((j, t) => a.Blocks[k].B.Rows[i].Values[t] * a.CY[j]).Sum()))).Sum();
            var r = new
            {
                ss.ObjValue,
                ss.Pi0,
                V = v,
                S = s,
                score_at_common_reference = v / s,
                core_fixed_cost = fy,
                config.FCB,
                status = sp.cpx.GetStatus().ToString()
            };
            sp.cpx.End();
            return r;
        }

        static CutResult Separate(Generic.Instance a, int k, double[] y, double eta, double[] core, double mu, bool cw)
        {
            var b = a.Blocks[k];
            var cpx = new Cplex();
            cpx.SetOut(null);
            cpx.SetParam(Cplex.Param.Threads, 1);
            cpx.SetParam(Cplex.Param.TimeLimit, 30.0);
            var pi = cpx.NumVarArray(a.CR.Length, 0, double.MaxValue);
            var p0 = cpx.NumVar(0, double.MaxValue);
            foreach (int l in a.CV)
            {
                var e = cpx.LinearNumExpr();
                var col = b.A.Columns[l];
                if (col != null)
                    for (int t = 0; t < col.NonZeroEntries.Count; t++)
                        e.AddTerm(col.Values[t], pi[col.NonZeroEntries[t]]);
                e.AddTerm(-b.c[l], p0);
                cpx.AddLe(e, 0);
            }

            var v = cpx.LinearNumExpr();
            var h = cpx.LinearNumExpr();
            double[] by = new double[a.CR.Length], bc = new double[a.CR.Length];
            foreach (int i in a.CR)
            {
                var r = b.B.Rows[i];
                if (r != null)
                    for (int t = 0; t < r.NonZeroEntries.Count; t++)
                    {
                        int j = r.NonZeroEntries[t];
                        by[i] += r.Values[t] * y[j];
                        bc[i] += r.Values[t] * core[j];
                    }

                v.AddTerm(b.b[i] - by[i], pi[i]);
                h.AddTerm(cw ? bc[i] - by[i] : bc[i] - b.b[i], pi[i]);
            }

            v.AddTerm(-eta, p0);
            h.AddTerm(cw ? mu - eta : mu, p0);
            cpx.AddLe(h, 1);
            cpx.AddMaximize(v);
            var sw = System.Diagnostics.Stopwatch.StartNew();
            bool ok = cpx.Solve();
            sw.Stop();
            if (!ok || cpx.GetStatus() != Cplex.Status.Optimal)
                throw new Exception("separation " + cpx.GetStatus());
            var pv = cpx.GetValues(pi);
            double p = cpx.GetValue(p0), rhs = 0;
            double[] normal = new double[y.Length + 1];
            normal[0] = p;
            foreach (int i in a.CR)
            {
                rhs += pv[i] * b.b[i];
                var r = b.B.Rows[i];
                if (r != null)
                    for (int t = 0; t < r.NonZeroEntries.Count; t++)
                        normal[r.NonZeroEntries[t] + 1] += pv[i] * r.Values[t];
            }

            double V = rhs - p * eta - y.Select((x, j) => x * normal[j + 1]).Sum(), S = p * mu + core.Select((x, j) => x * normal[j + 1]).Sum() - rhs;
            var res = new CutResult
            {
                objective = cpx.ObjValue,
                V = V,
                S = S,
                CW = V / (V + S),
                MWP = V / S,
                pi0 = p,
                seconds = sw.Elapsed.TotalSeconds,
                status = cpx.GetStatus().ToString(),
                normal = normal,
                rhs = rhs
            };
            cpx.End();
            return res;
        }

        static void Pair(string problem, Generic.Instance a, string output)
        {
            var rows = new List<object>();
            var points = new List<object>();
            int[] blocks = new[]
            {
                0,
                a.K / 2,
                a.K - 1
            }.Distinct().ToArray();
            foreach (int k in blocks)
            {
                using var oracle = new PSep(a, k, true, a.CY, 30);
                var ss = oracle.Separate(a.CY, 1, out var rc, false);
                if (oracle.LastStatus != Cplex.Status.Optimal || ss == null || ss.Pi0 <= 0 || !double.IsFinite(ss.YObjValue))
                    throw new Exception("core infeasible");
                double q = ss.YObjValue, mu = 1.1 * q;
                if (mu <= q + 1e-9)
                    mu = q + Math.Max(1e-4, 0.1 * Math.Abs(q));
                foreach (double fraction in new[]
                {
                    0.0,
                    0.5,
                    0.9
                }

                )
                {
                    var y = a.CY.Select(x => x * fraction).ToArray();
                    double eta = 0;
                    var cw = Separate(a, k, y, eta, a.CY, mu, true);
                    var mw = Separate(a, k, y, eta, a.CY, mu, false);
                    double n1 = Math.Sqrt(cw.normal.Sum(x => x * x)), n2 = Math.Sqrt(mw.normal.Sum(x => x * x));
                    double diff = cw.normal.Select((x, j) => Math.Abs(x / n1 - mw.normal[j] / n2)).Append(Math.Abs(cw.rhs / n1 - mw.rhs / n2)).Max();
                    rows.Add(new { problem, block = k, fraction, q, mu, raw_mu = 1.1 * q, CW = cw, MWP = mw, transform_error = Math.Abs(cw.objective - mw.objective / (1 + mw.objective)), cross_mwp_error = Math.Abs(cw.MWP - mw.MWP), canonical_max_diff = diff });
                    points.Add(new { block = k, fraction, y, eta, core = a.CY });
                }
            }

            Save(Path.Combine(output, "pairs.json"), rows);
            Save(Path.Combine(output, "points.json"), points);
        }

        static void NativePairs(string problem, Generic.Instance a, string output)
        {
            var rows = new List<object>();
            foreach (int k in new[]
            {
                0,
                a.K / 2,
                a.K - 1
            }.Distinct())
            {
                using var oracle = new PSep(a, k, true, a.CY, 30);
                var ss = oracle.Separate(a.CY, 1, out var rc, false);
                if (oracle.LastStatus != Cplex.Status.Optimal)
                    throw new Exception("core status");
                foreach (double fraction in new[]
                {
                    0.0,
                    0.5,
                    0.9
                }

                )
                {
                    var y = a.CY.Select(x => fraction * x).ToArray();
                    rows.Add(new { problem, block = k, fraction, CW = Native(problem, a, k, y, ss.YObjValue, true), MWP = Native(problem, a, k, y, ss.YObjValue, false) });
                }
            }

            Save(Path.Combine(output, "native_pairs.json"), rows);
        }

        static void Routed(string problem, Generic.Instance a, string output)
        {
            var rows = new List<object>();
            foreach (double fraction in new[]
            {
                0.0,
                0.5,
                0.9
            }

            )
                foreach (CT ct in new[]
                {
                    CT.CW,
                    CT.MW
                }

                )
                {
                    int k = 0;
                    var p = Params(problem, ct, a);
                    var sps = new Generic.Benders.SP[a.K];
                    sps[k] = new Generic.Benders.SP(a, k, ct, p.p, p.CompInf, p.FCB, p.TauBased, false, p.W0);
                    sps[k].SeparateP(k, a.CY, double.NaN, true, true, 1e-6, p.ReSol, out double q, out double st, out bool red);
                    sps[k].Inty = a.CY.ToArray();
                    sps[k].Intq = q;
                    sps[k].Intqf = q + (a.Blocks[k].f == null ? 0 : a.Blocks[k].f.Select((x, j) => x * a.CY[j]).Sum());
                    var y = a.CY.Select(x => x * fraction).ToArray();
                    var es = new double[a.K];
                    var ks = new List<int>
                    {
                        k
                    };
                    Generic.MPProM mpp = null;
                    var timer = System.Diagnostics.Stopwatch.StartNew();
                    var ds = BBC.Separate(a, sps, ct, es, y, true, ks, ks, p.PassFeas, p.SR, p.CPBMax, p.HMax, p.GCW, ref mpp, p.ReSol, p.TSVI1, p.TSVI2, p.TSKP, p.TSPOC, p.FNorm, 1, 1, 1e-6, p.ComFeas, null, false, out double obj, out double pi0, out var cuts);
                    timer.Stop();
                    var rr = new List<object>();
                    if (cuts != null && cuts[k] != null)
                        foreach (var ci in cuts[k])
                        {
                            double v = ci.RHS - ci.LHS(y, 0), s = ci.LHS(a.CY, 1.1 * q) - ci.RHS;
                            rr.Add(new { ci.E, ci.Y, ci.RHS, V = v, S = s, MWP = MechanismAudit.Finite(v / s), CW = MechanismAudit.Finite(v / (v + s)) });
                        }

                    rows.Add(new { problem, fraction, method = ct.ToString(), route = p.SR.ToString(), p.TauBased, q, obj, seconds = timer.Elapsed.TotalSeconds, cuts = rr });
                    sps[k].cpx?.End();
                }

            Save(Path.Combine(output, "routed.json"), rows);
        }

#if NDR_Baselines
        static bool NdrCore10(Generic.Instance a, string output)
        {
            a.CY = Enumerable.Repeat(1.0, a.BV.Length).ToArray();
            a.CO = null;
            var rows = new List<object>();
            bool feasible = true;
            for (int k = 0; k < a.K; k++)
            {
                using var oracle = new PSep(a, k, true, a.CY, 30);
                var ss = oracle.Separate(a.CY, 1, out var rc, false);
                bool ok = oracle.LastStatus == Cplex.Status.Optimal && ss != null && ss.Pi0 > 0 && double.IsFinite(ss.YObjValue);
                feasible &= ok;
                rows.Add(new { block = k, status = oracle.LastStatus.ToString(), feasible = ok, qOriginal = ok ? (double? )ss.YObjValue : null, etaOriginal = ok ? (double? )(1.1 * ss.YObjValue) : null });
            }

            Save(Path.Combine(output, "core10_check.json"), new { instance = a.Name, core = a.CY, feasible, blocks = rows, etaRule = "1.1Q(core)", scaled = false });
            return feasible;
        }

#endif
        public static int Main(string[] args)
        {
#if CHECK_EVERY_INTEGER
            if (args[0] == "bounds-test")
                return BoundsTests.Run();
#endif
            string mode = args[0], problem = args[1], data = args[2], output = args[3];
            Directory.CreateDirectory(output);
            try
            {
                var a = Load(problem, data);
#if NDR_Baselines
                if (problem == "NDR")
                {
                    bool coreOK = NdrCore10(a, output);
                    if (mode == "core-check")
                        return 0;
                    if (!coreOK)
                        throw new InvalidOperationException("NDR core y=1.0 is infeasible; no finite etaBar can be computed.");
                }

#endif
                Save(Path.Combine(output, "instance.json"), new { problem, a.Name, n = a.BV.Length, K = a.K, m = a.CV.Length, core = a.CY });
                if (mode == "pair")
                {
                    Pair(problem, a, output);
                    return 0;
                }

                if (mode == "native")
                {
                    NativePairs(problem, a, output);
                    return 0;
                }

                if (mode == "routed")
                {
                    Routed(problem, a, output);
                    return 0;
                }

                if (args[4] == "RNm" || args[4] == "RC")
                    throw new ArgumentException("Full-matrix RC excluded by experiment policy");
                CT ct = args[4] == "QRNm-D" ? CT.QRiemannNorm : args[4].StartsWith("RNm-D") ? CT.RiemannNorm : Enum.Parse<CT>(args[4]);
                var p = Params(problem, ct, a);
                p.Tlim = double.Parse(args[5]);
                if (args[4] == "RNm-D" || args[4] == "QRNm-D" || args[4] == "RNm-D-Raw")
                {
                    p.DiagRiemann = true;
                    p.DirectDiagonalRiemann = true;
                    p.NormalizeRiemannHistoryNormals = args[4] != "RNm-D-Raw";
                }

#if CHECK_EVERY_INTEGER
                p.HMax = int.Parse(Environment.GetEnvironmentVariable("DBD_INNER_BUDGET") ?? "10");
                p.CPBMax = int.Parse(Environment.GetEnvironmentVariable("DBD_CUT_CAP") ?? "1");
                if (p.HMax < 1 || p.CPBMax < 1 || p.CPBMax > p.HMax)
                    throw new ArgumentException("Invalid projection/cut budget");
#endif
                if (args.Length > 6)
                    p.Conv = double.Parse(args[6]);
#if FLACP_C
                Save(Path.Combine(output, "effective_config.json"), new { method = args[4], SR = p.SR.ToString(), p.TauBased, p.CompInf, p.FCB, p.ReSol, p.ExactLazyCheck, p.Tlim, p.Conv, p.p, p.Scale, p.DiagRiemann, p.DirectDiagonalRiemann, p.NormalizeRiemannHistoryNormals, p.RiemannLambda, blocks = a.K, variables = a.BV.Length });
#else
                Save(Path.Combine(output, "effective_config.json"), new { method = args[4], SR = p.SR.ToString(), p.TauBased, p.CompInf, p.FCB, p.ReSol, p.ExactLazyCheck, ExactCheckEveryIntegerCandidate = p.ExactLazyCheck, p.Tlim, p.Conv, p.HMax, p.CPBMax, p.p, p.Scale, p.DiagRiemann, p.DirectDiagonalRiemann, p.NormalizeRiemannHistoryNormals, p.RiemannLambda, blocks = a.K, variables = a.BV.Length });
#endif
                MechanismAudit.Start(a.Name, args[4], p);
                var s = BBC.Solve(a, p, problem == "NDR" ? 5 : 0);
                MechanismAudit.Finish(s);
                StopPolicy.Finish(output);
#if FLACP_C
                Save(Path.Combine(output, "solution.json"), new { s.Time, s.ValidationStatus, s.HitTimeLimit, Objective = MechanismAudit.Finite(s.ObjectiveValue), Gap = MechanismAudit.Finite(s.Gap), Bound = MechanismAudit.Finite(s.BestBound) });
#else
                Save(Path.Combine(output, "solution.json"), new { s.Time, s.ValidationStatus, s.HitTimeLimit, s.MasterObjectiveValue, s.ValidationGap, s.Y, s.E, Objective = MechanismAudit.Finite(s.ObjectiveValue), Gap = MechanismAudit.Finite(s.Gap), Bound = MechanismAudit.Finite(s.BestBound) });
#endif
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
