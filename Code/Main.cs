// BBC.Solve controls the search. The instance adapters provide the executable entry points.
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using System.Runtime.CompilerServices;
using ILOG.Concert;
using ILOG.CPLEX;
using System.IO;
using System.ComponentModel;

namespace DBD
{
    public partial class BBC
    {
        public class SharedObjects
        {
#if ASSIGNMENT_ORACLE
            // One reproducible random stream per solve, shared by all nodes/callbacks.
            public const int ClientSamplingSeed = 20260930;
            public readonly Random ClientSamplingRandom = new Random(ClientSamplingSeed);
            public int ClientSamplingCalls;
#endif
            public double[] ly;
            public double[] le;
            public double[] pyf;
            public double[] ssf;
            public int attempts;
            public int[] ssa;
            public List<double> rngs;
            public Generic.Benders.RiemannianMetric riemannMetric;
            // H-历史诱导割: 保存原始 CT (HC/HMIS/HMW/HCW), parameters.CT 已映射回 base
            public CT originalCT;
            // 诊断计数器
            public int callbackCount;
            public int cutsAddedTotal;
            public int exactCheckCalls;
            public int exactCheckCuts;
            public double exactCheckSeconds;
            public double totalSeparateTime;
            public double totalProjectTime;
            public int totalProjectCount;
            public double totalModelBuildTime;
            // 法向量收集
            public List<double[]> cutNormals;
            public List<int> cutIterations;
            public List<bool> cutIsOpt;
            private List<Generic.Benders.CInf> pendingMetricCuts;
            private List<double> pendingMetricViolations;
#if NETWORK
            private List<Generic.Benders.CInf> pendingExactCuts = new List<Generic.Benders.CInf>();
            private List<double> pendingExactViolations = new List<double>();
            public void AddExactMetricCut(Generic.Benders.CInf ci, double violation)
            {
                pendingExactCuts.Add(ci.Clone());
                pendingExactViolations.Add(violation);
            }

#endif
            public DateTime hardLimitStartUtc;
            public double hardTimeLimitSeconds;
            public bool hardTimeLimitHit;
            public SharedObjects(int n, int K)
            {
                ly = Enumerable.Repeat(-1.0, n).ToArray();
                le = Enumerable.Repeat(double.MinValue, K).ToArray();
                pyf = new double[n];
                ssf = new double[K];
                ssa = new int[K];
                attempts = 0;
                rngs = new List<double>();
                callbackCount = 0;
                cutsAddedTotal = 0;
                totalSeparateTime = 0;
                totalProjectTime = 0;
                totalProjectCount = 0;
                totalModelBuildTime = 0;
                cutNormals = new List<double[]>();
                cutIterations = new List<int>();
                cutIsOpt = new List<bool>();
                pendingMetricCuts = new List<Generic.Benders.CInf>();
                pendingMetricViolations = new List<double>();
                hardLimitStartUtc = DateTime.UtcNow;
                hardTimeLimitSeconds = 0;
                hardTimeLimitHit = false;
            }

            public void SetPendingMetricCuts(List<Generic.Benders.CInf> cuts, List<double> violations)
            {
                ClearPendingMetricCuts();
#if FLACP_C
                if (riemannMetric == null || cuts == null || violations == null)
#else
                if (cuts == null || violations == null)
#endif
                    return;
                int count = Math.Min(cuts.Count, violations.Count);
                for (int i = 0; i < count; i++)
                {
                    if (cuts[i] == null)
                        continue;
                    pendingMetricCuts.Add(cuts[i]);
                    pendingMetricViolations.Add(violations[i]);
                }
            }

            public void CommitPendingMetricCuts()
            {
                MechanismAudit.Submitted(pendingMetricCuts.Count, pendingMetricCuts);
                long auditMetric = MechanismAudit.Tick();
#if NETWORK
                var allCuts = pendingMetricCuts.Concat(pendingExactCuts).ToList();
                var allViolations = pendingMetricViolations.Concat(pendingExactViolations).ToList();
                if (riemannMetric != null && allCuts.Count > 0)
                    riemannMetric.UpdateBatch(allCuts, allViolations);
#else
                if (riemannMetric != null && pendingMetricCuts.Count > 0)
                    riemannMetric.UpdateBatch(pendingMetricCuts, pendingMetricViolations);
#endif
                MechanismAudit.Cost("metric", auditMetric);
                MechanismAudit.Metric(riemannMetric);
                ClearPendingMetricCuts();
            }

            public void ClearPendingMetricCuts()
            {
                pendingMetricCuts.Clear();
                pendingMetricViolations.Clear();
#if NETWORK
                pendingExactCuts.Clear();
                pendingExactViolations.Clear();
#endif
            }

            public void StartHardTimer(double seconds)
            {
                hardLimitStartUtc = DateTime.UtcNow;
                hardTimeLimitSeconds = seconds;
                hardTimeLimitHit = false;
            }

            public double ElapsedWallSeconds()
            {
                return (DateTime.UtcNow - hardLimitStartUtc).TotalSeconds;
            }

            public bool IsHardTimeLimitReached()
            {
                if (hardTimeLimitSeconds <= 0)
                    return false;
                if (ElapsedWallSeconds() < hardTimeLimitSeconds)
                    return false;
                hardTimeLimitHit = true;
                return true;
            }
        }

        public static List<IRange> ToRange(List<Generic.Benders.CInf>[] ics, List<Generic.Benders.CInf[]> acs, bool slim, Master master, double[] soly, double[] sole, double cv)
        {
            int K = sole.Length;
            List<IRange> cuts = new List<IRange>();
            if (acs != null)
            {
                foreach (var ac in acs)
                {
                    if (slim)
                    {
                        cuts.AddRange(Generic.Benders.CInf.AggregateCuts(ac, master.cplex, master.y, master.e));
                    }
                    else
                    {
                        if (ics == null)
                            ics = new List<Generic.Benders.CInf>[K];
                        for (int k = 0; k < K; k++)
                        {
                            if (ac[k] == null)
                                continue;
                            if (ics[k] == null)
                                ics[k] = new List<Generic.Benders.CInf>
                                {
                                    ac[k]
                                };
                            else
                                ics[k].Add(ac[k]);
                        }
                    }
                }
            }

            if (ics != null)
            {
                for (int k = 0; k < K; k++)
                {
                    if (ics[k] == null)
                        continue;
                    foreach (var ci in ics[k])
                    {
                        var lhs = ci.LHS(soly, sole[k]);
                        if (ci.LHS(soly, sole[k]) < ci.RHS - cv)
                            cuts.Add(ci.ToCut(master.cplex, master.y, master.e[k]));
                    }
                }
            }

            return cuts;
        }

        private static List<IRange> HandleSeparation(SharedObjects sharedObjects, Generic.Instance instance, ParameterSet parameters, long node_depth, double gap, double[] sole, double[] soly, Generic.Benders.SP[] sps, ref Generic.MPProM mppc, Master master, ref double lpi0, double pi0_max, double th, double cv)
        {
            List<IRange> cuts = new List<IRange>();
            var selectedMetricCuts = new List<Generic.Benders.CInf>();
            var selectedMetricViolations = new List<double>();
            sharedObjects.ClearPendingMetricCuts();
            if (sharedObjects.IsHardTimeLimitReached())
                return cuts;
            List<int> ks = Enumerable.Range(0, instance.K).ToList();
            if (sharedObjects.attempts > 0 && parameters.SSP < 1)
                ks = ks.OrderByDescending(k => sharedObjects.ssf[k] / sharedObjects.ssa[k]).ToList();
            int vr = 0;
            while (true)
            {
                if (sharedObjects.IsHardTimeLimitReached())
                    break;
                List<int> kss = null;
                if (sharedObjects.attempts > 0 && parameters.SSP < 1 && ks.Count * parameters.SSP > 1)
                    kss = ks.Take((int)(parameters.SSP * instance.K)).ToList();
                else
                    kss = ks.ToList();
                List<int> _kss = null;
                if (kss.Count > parameters.SSize)
                {
                    var ps = kss.Select(k => instance.Blocks[k].P).ToArray();
                    ps = ps.Times(1.0 / ps.Sum());
                    for (int _k = 1; _k < ps.Length; _k++)
                    {
                        ps[_k] += ps[_k - 1];
                    }

#if NDR_Baselines
                    var _smpl = ps.Sample(parameters.SSize, sharedObjects.ClientSamplingRandom);
#else
                    var _smpl = ps.Sample(parameters.SSize, new Random((int)node_depth));
#endif
                    if (_smpl != null)
                        _kss = _smpl.Select(_k => kss[_k]).ToList();
                }

                if (_kss == null)
                    _kss = kss.ToList();
#if NDR_Baselines
                MechanismAudit.Emit("client_selection", new { policy = "single_aggregate_block", seed = 0, sequence = ++sharedObjects.ClientSamplingCalls, depth = node_depth, selected = _kss.ToArray(), eligible = kss.Count });
#elif PMEDIAN
                MechanismAudit.Emit("client_selection", new { policy = "depth_seeded_scenario_sampling", seed = (int)node_depth, sequence = ++sharedObjects.ClientSamplingCalls, depth = node_depth, selected = _kss.ToArray(), eligible = kss.Count });
#endif
                foreach (int k in kss)
                    sharedObjects.ssa[k]++;
                sharedObjects.attempts++;
                sole.CopyTo(sharedObjects.le, 0);
                soly.CopyTo(sharedObjects.ly, 0);
                foreach (int j in instance.BV.Where(j => soly[j] > 0))
                    sharedObjects.pyf[j]++;
                // 重置诊断计数器
                _diagSeparateTime = 0;
                _diagProjectTime = 0;
                _diagProjectCount = 0;
                _diagModelBuildTime = 0;
                // H-历史诱导割: 设置 ThreadStatic 上下文; sps[k].CT 已设为 base, 用 sharedObjects.originalCT (HC/HMIS/...) 标记 H-身份
                HCutContext.Set(sharedObjects.originalCT, sharedObjects.riemannMetric, parameters.RiemannAlpha, sharedObjects.riemannMetric != null ? sharedObjects.riemannMetric.GetLambda() : 1.0);
                Generic.Benders.SSol[] bd_sol;
                double bd_obj;
                double bpi0;
                List<Generic.Benders.CInf>[] icis;
                try
                {
                    bd_sol = Separate(instance, sps, parameters.CT.BaseLinear(), sole, soly, node_depth == 0, _kss, kss, parameters.PassFeas, parameters.SR, parameters.CPBMax, gap < parameters.GSw ? 0 : parameters.HMax, parameters.GCW, ref mppc, parameters.ReSol, parameters.TSVI1, parameters.TSVI2, parameters.TSKP, parameters.TSPOC, parameters.FNorm, pi0_max, lpi0, th, parameters.ComFeas, sharedObjects.riemannMetric, parameters.DiagRiemann, out bd_obj, out bpi0, out icis);
                }
                finally
                {
                    HCutContext.Clear();
                }

                if (icis != null)
                    for (int k = 0; k < icis.Length; k++)
                        if (icis[k] != null)
                            foreach (var ci in icis[k])
                                MechanismAudit.Returned(k, ci, soly, sole[k], cv, "guided", sharedObjects.IsHardTimeLimitReached());
                if (sharedObjects.IsHardTimeLimitReached())
                    break;
                // 收集诊断数据
                sharedObjects.totalSeparateTime += _diagSeparateTime;
                sharedObjects.totalProjectTime += _diagProjectTime;
                sharedObjects.totalProjectCount += _diagProjectCount;
                sharedObjects.totalModelBuildTime += _diagModelBuildTime;
                lpi0 = bpi0;
                selectedMetricCuts.Clear();
                selectedMetricViolations.Clear();
                if (icis == null)
                {
                    if (bd_sol != null)
                    {
                        cuts = CreateCuts(bd_sol, bd_obj, soly, sole, cv, instance, master, parameters.ST);
                        // 收集 bd_sol 路径的法向量
                        for (int k = 0; k < instance.K; k++)
                        {
                            if (bd_sol[k] == null || bd_sol[k].ObjValue <= cv)
                                continue;
                            var ci_bd = bd_sol[k].ToCInf(instance, k);
                            MechanismAudit.Returned(k, ci_bd, soly, sole[k], cv, "guided", false);
                            if (ci_bd.LHS(soly, sole[k]) < ci_bd.RHS - cv)
                            {
                                MechanismAudit.Stage(k, ci_bd);
                                selectedMetricCuts.Add(ci_bd);
                                selectedMetricViolations.Add(ci_bd.RHS - ci_bd.LHS(soly, sole[k]));
                                int dim = ci_bd.Y.Length + 1;
                                double[] normal = new double[dim];
                                normal[0] = ci_bd.E;
                                for (int j = 0; j < ci_bd.Y.Length; j++)
                                    normal[j + 1] = ci_bd.Y[j];
                                double nrm = 0;
                                for (int j = 0; j < dim; j++)
                                    nrm += normal[j] * normal[j];
                                nrm = Math.Sqrt(nrm);
                                if (nrm > 1e-12)
                                    for (int j = 0; j < dim; j++)
                                        normal[j] /= nrm;
                                sharedObjects.cutNormals.Add(normal);
                                sharedObjects.cutIterations.Add(sharedObjects.callbackCount);
                                sharedObjects.cutIsOpt.Add(ci_bd.E > 0);
                            }
                        }
                    }
                }
                else
                {
                    cuts = new List<IRange>();
                    for (int k = 0; k < instance.K; k++)
                    {
                        if (icis[k] == null)
                            continue;
                        bool ssf = false;
                        foreach (var ci in icis[k])
                        {
                            var lhs = ci.LHS(soly, sole[k]);
                            if (lhs < ci.RHS - cv)
                            {
                                MechanismAudit.Stage(k, ci);
                                cuts.Add(ci.ToCut(master.cplex, master.y, master.e[k]));
                                selectedMetricCuts.Add(ci);
                                selectedMetricViolations.Add(ci.RHS - lhs);
                                ssf = true;
                                // 收集割法向量
                                int dim = ci.Y.Length + 1;
                                double[] normal = new double[dim];
                                normal[0] = ci.E;
                                for (int j = 0; j < ci.Y.Length; j++)
                                    normal[j + 1] = ci.Y[j];
                                double nrm = 0;
                                for (int j = 0; j < dim; j++)
                                    nrm += normal[j] * normal[j];
                                nrm = Math.Sqrt(nrm);
                                if (nrm > 1e-12)
                                    for (int j = 0; j < dim; j++)
                                        normal[j] /= nrm;
                                sharedObjects.cutNormals.Add(normal);
                                sharedObjects.cutIterations.Add(sharedObjects.callbackCount);
                                sharedObjects.cutIsOpt.Add(ci.E > 0);
                            }
                        }

                        if (ssf)
                            sharedObjects.ssf[k]++;
                    }
                }

                if (parameters.CT.Lp(true) || vr > parameters.VR)
                {
                    if (cuts.Count > 0)
                        break;
                    ks = ks.Except(kss).ToList();
                    if (ks.Count == 0)
                        break;
                }

                vr++;
            }

            sharedObjects.SetPendingMetricCuts(selectedMetricCuts, selectedMetricViolations);
            return cuts;
        }

        private static void CreateMasterILP(Cplx model, Generic.Instance instance, INumVar[] y, INumVar[] e, double scale, bool relax)
        {
            ILinearNumExpr objExpr = model.LinearNumExpr();
#if NETWORK
            objExpr.Constant = instance.ObjectiveConstant;
#endif
            for (int j = 0; j < y.Length; j++)
            {
                y[j] = model.NumVar(0, 1, relax ? NumVarType.Float : NumVarType.Bool, "y." + j);
                model.Add(y[j]);
                if (instance.f != null)
                    objExpr.AddTerm(instance.f[j] * scale, y[j]);
            }

            for (int k = 0; k < e.Length; k++)
            {
                e[k] = model.NumVar(0, double.MaxValue, "e." + k);
                model.Add(e[k]);
                objExpr.AddTerm(scale * instance.Blocks[k].P, e[k]);
            }

            model.AddMinimize(objExpr);
            if (instance.D != null)
            {
                for (int i = 0; i < instance.D.RowCount; i++)
                {
                    ILinearNumExpr expr = model.LinearNumExpr();
                    for (int _j = 0; _j < instance.D.Rows[i].NonZeroEntries.Count; _j++)
                    {
                        int j = instance.D.Rows[i].NonZeroEntries[_j];
                        double v = instance.D.Rows[i].Values[_j];
                        expr.AddTerm(y[j], v);
                    }

                    model.AddGe(expr, instance.d[i]);
                }
            }
        }

        public static Solution Solve(Generic.Instance instance, ParameterSet parameters, long sf_level)
        {
            // === H-历史诱导割: 保存原始 CT, 通过 HCutContext.ActiveCT 单独传播 H-身份 ===
            // 注意 (修订): 不再 mutate parameters.CT, 因为对偶 LP 等大量代码依赖 ct == CT.MIS/MW/CW/C 精确匹配,
            // 任何 mutation 都会破坏 plain MIS/MW 的正常运行. 改为在每个具体注入点用 ct.BaseLinear() 比较.
            CT _originalCT = parameters.CT;
            // parameters.CT 保持原值 (HC/HMIS/HMW/HCW). 路由由各处显式 (ct == BASE || ct == HX) 完成.
            // === Cutting Plane 模式分流 ===
            // 若 UseCP=true, 走 LP-松弛 + 显式循环加割路径 (经典 Kelley);
            // 否则保持原 Branch-and-Benders-Cut (callback) 流程, 调用方完全无需改动.
            if (parameters.UseCP)
                return SolveCP(instance, parameters);
            // H-历史诱导割: SP 内部使用 base CT (HMIS → MIS, HMW → MW 等), 这样所有 sps[k].CT == X 检查正常工作
            // 偏离系数通过 HCutContext (ThreadStatic) 单独传播, parameters.CT 保持原始 H-CT 值.
            CT _effectiveCT = parameters.CT.BaseLinear();
            Generic.Benders.SP[] sps = new Generic.Benders.SP[instance.K];
            for (int k = 0; k < instance.K; k++)
            {
                sps[k] = new Generic.Benders.SP(instance, k, (parameters.SR.IsGP() || parameters.SR == SR.RP) ? CT.C : _effectiveCT, parameters.p, parameters.CompInf, parameters.FCB, parameters.TauBased, false, parameters.W0);
            }

            List<Generic.Benders.CInf>[] incs = null;
            double[] intq = null;
            double scale = 1;
            if (_effectiveCT == CT.MW || _effectiveCT == CT.CW || parameters.Scale == Scale.Max || parameters.Scale == Scale.Mean || (parameters.InPOC && _effectiveCT != CT.MIS))
            {
                incs = new List<Generic.Benders.CInf>[instance.K];
                intq = new double[instance.K];
                double[] ecs = new double[instance.K];
                for (int k = 0; k < instance.K; k++)
                {
                    var ci = sps[k].SeparateP(k, parameters.CY, double.NaN, true, true, 1e-6, parameters.ReSol, out double obj_k, out double time_k, out bool red_k);
                    incs[k] = new List<Generic.Benders.CInf>
                    {
                        ci
                    };
                    intq[k] = obj_k;
                    ecs[k] = 1;
                    if (instance.Blocks[k].f == null)
                    {
                        if (parameters.Scale == Scale.Max)
                            ecs[k] = instance.BV.Max(j => Math.Abs(incs[k][0].Y[j]));
                        if (parameters.Scale == Scale.Mean)
                            ecs[k] = instance.BV.Average(j => Math.Abs(incs[k][0].Y[j]));
                    }
                    else
                    {
                        if (parameters.Scale == Scale.Max)
                            ecs[k] = instance.BV.Max(j => Math.Abs(instance.Blocks[k].f[j] - incs[k][0].Y[j]));
                        if (parameters.Scale == Scale.Mean)
                            ecs[k] = instance.BV.Average(j => Math.Abs(instance.Blocks[k].f[j] - incs[k][0].Y[j]));
                    }
                }

                scale = ecs.Average();
#if NETWORK
                if (!double.IsFinite(scale) || scale <= 1e-15)
                    scale = 1;
#endif
            }

            if (parameters.Scale == Scale.YfMean)
            {
                double[] ecs = new double[instance.K];
                for (int k = 0; k < instance.K; k++)
                    ecs[k] = instance.BV.Average(j => Math.Abs(instance.Blocks[k].f[j]));
                scale = ecs.Average();
#if NETWORK
                if (!double.IsFinite(scale) || scale <= 1e-15)
                    scale = 1;
#endif
            }

            if (incs != null)
                for (int k = 0; k < instance.K; k++)
                    incs[k][0].Scale(scale);
            instance.UpdateObj(scale);
            for (int k = 0; k < instance.K; k++)
            {
                if (intq != null)
                {
                    intq[k] /= scale;
                    sps[k].Intqf = sps[k].Intq = intq[k];
                    if (instance.Blocks[k].f != null)
                        sps[k].Intqf += instance.Blocks[k].f.Prod(parameters.CY);
                    sps[k].Inty = parameters.CY.ToArray();
                }

                sps[k].ResetKPP();
            }

            if (parameters.SR == SR.Su || parameters.SR == SR.Generic)
            {
                for (int k = 0; k < instance.K; k++)
                    sps[k].Setup();
            }

#if ASSIGNMENT_ORACLE
            MechanismAudit.Emit("reference", new { core = parameters.CY, scale, qScaled = intq, etaScaled = intq?.Select(v => 1.1 * v).ToArray(), qOriginal = intq?.Select(v => v * scale).ToArray(), etaOriginal = intq?.Select(v => 1.1 * v * scale).ToArray() });
#endif
            Master master = new Master(instance, scale, parameters.InPOC ? incs : null, false);
#if PMEDIAN
            string startFile = Environment.GetEnvironmentVariable("DBD_MIP_START");
            if (!string.IsNullOrEmpty(startFile))
            {
                using var doc = System.Text.Json.JsonDocument.Parse(File.ReadAllText(startFile));
                var sy = doc.RootElement.GetProperty("y").EnumerateArray().Select(x => x.GetDouble()).ToArray();
                var se = doc.RootElement.GetProperty("e").EnumerateArray().Select(x => x.GetDouble() / scale).ToArray();
                if (sy.Length != master.y.Length || se.Length != master.e.Length)
                    throw new InvalidOperationException("MIP start dimensions");
                master.cplex.AddMIPStart(master.y.Concat(master.e).ToArray(), sy.Concat(se).ToArray(), Cplex.MIPStartEffort.NoCheck);
                MechanismAudit.Emit("common_mip_start", new { y = sy, e = se, policy = "independent raw graph verified first-budget-arcs solution" });
            }

#endif
            MechanismAudit.Initial(parameters.InPOC ? incs : null, scale);
#if NETWORK_BASELINE
            MechanismAudit.Emit("reference", new { core = parameters.CY, scale, qScaled = intq, etaScaled = intq?.Select(v => 1.1 * v).ToArray(), qOriginal = intq?.Select(v => v * scale).ToArray(), etaOriginal = intq?.Select(v => 1.1 * v * scale).ToArray() });
#endif
            master.cplex.SetParam(Cplex.Param.Preprocessing.Presolve, false);
            master.cplex.SetParam(Cplex.Param.Threads, 1);
#if NETWORK_SEED
            if (instance.MasterRandomSeed.HasValue)
                master.cplex.SetParam(Cplex.Param.RandomSeed, instance.MasterRandomSeed.Value);
#endif
            if (MechanismAudit.Enabled)
            {
#if PROFILE_SEED
                master.cplex.SetParam(Cplex.Param.RandomSeed, 20260930);
#else
                // Original author profile: leave RandomSeed at the installed CPLEX default.
#endif
                string nodeDirectory = Environment.GetEnvironmentVariable("DBD_NODE_DIR");
                if (!string.IsNullOrEmpty(nodeDirectory))
                {
                    System.IO.Directory.CreateDirectory(nodeDirectory);
                    master.cplex.SetParam(Cplex.Param.MIP.Strategy.File, 3);
                    master.cplex.SetParam(Cplex.Param.WorkMem, 2048.0);
                    master.cplex.SetParam(Cplex.Param.WorkDir, nodeDirectory);
                }

                master.cplex.Use(new MechanismAudit.Progress());
            }

            if (parameters.Tlim > 0)
                master.cplex.SetParam(Cplex.Param.TimeLimit, parameters.Tlim);
            if (parameters.Conv > 0)
                master.cplex.SetParam(Cplex.Param.MIP.Tolerances.MIPGap, parameters.Conv);
            master.cplex.SetParam(Cplex.Param.MIP.Strategy.Search, Cplex.MIPSearch.Traditional);
#if NETWORK
            master.cplex.SetParam(Cplex.Param.MIP.Tolerances.Integrality, 1e-9);
#endif
            double th1 = 1e-6, th2 = 1e-8;
            if (parameters.CT == CT.C || parameters.CT == CT.HC)
                parameters.VR = 1;
            SharedObjects sharedObjects = new SharedObjects(instance.BV.Length, instance.K);
            sharedObjects.originalCT = parameters.CT; // 保存原始 CT (HC/HMIS/...) 供 HCutContext 用
            // 初始化黎曼度量矩阵 (使用参数中的 λ)
            double rLambda = parameters.RiemannLambda;
            if (parameters.CT == CT.RiemannLp || parameters.CT == CT.RiemannL1 || parameters.CT == CT.RiemannLI)
#if COMPACT_DIAGONAL
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda, parameters.DirectDiagonalRiemann);
#else
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda);
#endif
            else if (parameters.CT == CT.RiemannED)
                sharedObjects.riemannMetric = new Generic.Benders.ExponentialDecayMetric(1 + instance.BV.Length, decayFactor: 0.95);
            else if (parameters.CT == CT.RiemannSW)
                sharedObjects.riemannMetric = new Generic.Benders.SlidingWindowMetric(1 + instance.BV.Length);
            else if (parameters.CT == CT.RiemannCC)
                sharedObjects.riemannMetric = new Generic.Benders.ConditionControlledMetric(1 + instance.BV.Length, conditionNumber: 1000.0, frequency: 5);
            else if (parameters.CT == CT.RiemannAD)
                sharedObjects.riemannMetric = new Generic.Benders.AdaptiveDecayMetric(1 + instance.BV.Length, maxDecay: 0.98, targetCondition: 1e6);
            else if (parameters.CT == CT.RiemannNorm)
#if COMPACT_DIAGONAL
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda, parameters.DirectDiagonalRiemann);
#else
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda);
#endif
            else if (parameters.CT == CT.QRiemannNorm)
                sharedObjects.riemannMetric = new Generic.Benders.QualityAwareRiemannianMetric(1 + instance.BV.Length, rLambda);
            // H-历史诱导线性割 (HC/HMIS/HMW/HCW): 沿用 y 空间 RiemannianMetric
            else if (parameters.CT.IsHistoryLinear())
#if COMPACT_DIAGONAL
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda, parameters.DirectDiagonalRiemann);
#else
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda);
#endif
            // 设置条件数上限
            if (sharedObjects.riemannMetric != null)
            {
                sharedObjects.riemannMetric.DiagonalOnly = parameters.DiagRiemann;
                sharedObjects.riemannMetric.StoreDiagonalOnly = parameters.DirectDiagonalRiemann;
                sharedObjects.riemannMetric.NormalizeHistoryNormals = parameters.NormalizeRiemannHistoryNormals;
            }

            if (sharedObjects.riemannMetric != null)
                sharedObjects.riemannMetric.MaxCondition = parameters.RiemannMaxCond;
            // 方案1: 设置效果加权强度
            if (sharedObjects.riemannMetric != null)
                sharedObjects.riemannMetric.ViolationScale = parameters.RiemannViolationScale;
            var lazy_callback = new BendersLazyConsCallback(master, instance, parameters, sps, sharedObjects, 1, th1, th2);
            master.cplex.Use(lazy_callback);
            BendersUserCutCallback user_callback = null;
            if (sf_level >= 0)
            {
                user_callback = new BendersUserCutCallback(master, instance, parameters, sf_level, sps, sharedObjects, 1, th1, th2);
                master.cplex.Use(user_callback);
            }

            System.IO.StringWriter sw = new System.IO.StringWriter();
            master.cplex.SetOut(sw);
            sharedObjects.StartHardTimer(parameters.Tlim);
            var start = master.cplex.GetCplexTime();
            Solution s = new Solution();
            if (master.cplex.Solve())
            {
                s.Time = sharedObjects.ElapsedWallSeconds();
                s.ObjectiveValue = master.cplex.GetObjValue();
                s.MasterObjectiveValue = s.ObjectiveValue;
                s.Gap = master.cplex.GetMIPRelativeGap();
                s.SolverGap = s.Gap;
                s.BestBound = master.cplex.GetBestObjValue();
                s.SolverStatus = master.cplex.GetCplexStatus().ToString();
                s.Status = master.cplex.GetStatus();
                s.E = master.cplex.GetValues(master.e);
                s.Y = master.cplex.GetValues(master.y);
            }
            else
            {
                s.Time = sharedObjects.ElapsedWallSeconds();
                try
                {
                    s.ObjectiveValue = master.cplex.GetObjValue();
                    s.MasterObjectiveValue = s.ObjectiveValue;
                    s.Gap = master.cplex.GetMIPRelativeGap();
                    s.SolverGap = s.Gap;
                    s.BestBound = master.cplex.GetBestObjValue();
                    s.Status = master.cplex.GetStatus();
                    s.E = master.cplex.GetValues(master.e);
                    s.Y = master.cplex.GetValues(master.y);
                }
                catch
                {
                    s.Gap = 1.0;
                }

                s.SolverStatus = master.cplex.GetCplexStatus().ToString();
            }

            s.HitTimeLimit = sharedObjects.hardTimeLimitHit || s.SolverStatus.Contains("TimeLim");
            s.ActualCutsAdded = sharedObjects.cutsAddedTotal;
            s.ExactCheckCalls = sharedObjects.exactCheckCalls;
            s.ExactCheckCuts = sharedObjects.exactCheckCuts;
            s.ExactCheckTime = sharedObjects.exactCheckSeconds;
            ValidateFinalSolution(instance, parameters, scale, s);
            int[] callsFeas = new int[instance.K];
            int[] callsOpt = new int[instance.K];
            for (int k = 0; k < instance.K; k++)
            {
                callsFeas[k] = sps[k].CallsFeas;
                callsOpt[k] = sps[k].CallsOpt;
                sps[k].Dispose();
            }

            lazy_callback.Dispose();
            if (user_callback != null)
                user_callback.Dispose();
            master.Dispose();
            s.CF = callsFeas.Sum();
            s.CO = callsOpt.Sum();
            // === 诊断输出 ===
            Console.WriteLine(string.Format("  [诊断] callbacks={0}, cutsAdded={1}, subCalls(F={2},O={3}), " + "separateT={4:F3}s, projectT={5:F3}s(n={6}), modelBuildT={7:F3}s", sharedObjects.callbackCount, sharedObjects.cutsAddedTotal, s.CF, s.CO, sharedObjects.totalSeparateTime, sharedObjects.totalProjectTime, sharedObjects.totalProjectCount, sharedObjects.totalModelBuildTime));
            // === 度量矩阵诊断 ===
            if (sharedObjects.riemannMetric != null)
            {
                var rm = sharedObjects.riemannMetric;
                int mdim = rm.GetDimension();
                int showDim = Math.Min(6, mdim);
                // 对角元素
                double[] diag = new double[showDim];
                double maxDiag = 0, minDiag = double.MaxValue, trace = 0;
                for (int i = 0; i < mdim; i++)
                {
                    double mii = rm.GetM(i, i);
                    trace += mii;
                    if (i < showDim)
                        diag[i] = mii;
                    if (mii > maxDiag)
                        maxDiag = mii;
                    if (mii > 1e-15 && mii < minDiag)
                        minDiag = mii;
                }

                double condNum = minDiag > 1e-15 ? maxDiag / minDiag : double.PositiveInfinity;
                // E方向的对角值 vs Y方向的平均对角值
                double m00 = rm.GetM(0, 0);
                double avgYdiag = 0;
                int yCount = 0;
                for (int i = 1; i < mdim; i++)
                {
                    double mii = rm.GetM(i, i);
                    if (mii > 1e-15)
                    {
                        avgYdiag += mii;
                        yCount++;
                    }
                }

                if (yCount > 0)
                    avgYdiag /= yCount;
                // 非对角元素统计 (采样)
                double maxOffDiag = 0;
                int offDiagNonzero = 0;
                int sampleLimit = Math.Min(100, mdim);
                for (int i = 0; i < sampleLimit; i++)
                    for (int j = i + 1; j < sampleLimit; j++)
                    {
                        double mij = Math.Abs(rm.GetM(i, j));
                        if (mij > 1e-15)
                            offDiagNonzero++;
                        if (mij > maxOffDiag)
                            maxOffDiag = mij;
                    }

                Console.WriteLine(string.Format("  [度量] updates={0}, dim={1}, trace={2:E3}, cond={3:F1}, " + "M[0,0]={4:F2}(E), avgM[j,j]={5:F4}(Y), ratio={6:F1}x, " + "maxOffDiag={7:E3}, offDiagNZ={8}", rm.UpdateCount, mdim, trace, condNum, m00, avgYdiag, avgYdiag > 1e-15 ? m00 / avgYdiag : 0, maxOffDiag, offDiagNonzero));
                Console.WriteLine(string.Format("  [度量] diag[0..{0}]=[{1}]", showDim - 1, string.Join(", ", diag.Select(d => d.ToString("F3")))));
            }

            if (MechanismAudit.Enabled)
                File.WriteAllText(Path.Combine(Environment.GetEnvironmentVariable("DBD_AUDIT_DIR"), "cplex.log"), sw.ToString());
            var op = sw.ToString().Split('\n');
            bool usercuts_set = false;
            for (int l = 0; l < op.Length; l++)
            {
                string ln = op[l];
                if (ln.StartsWith("User cuts applied:"))
                {
                    s.UserCuts = int.Parse(ln.Substring("User cuts applied:".Length + 1));
                    usercuts_set = true;
                }

                if (usercuts_set)
                    break;
            }

            if (s.UserCuts == 0)
                s.UserCuts = s.CF + s.CO;
            // 传递法向量
            s.CutNormals = sharedObjects.cutNormals;
            s.CutIterations = sharedObjects.cutIterations;
            s.CutIsOpt = sharedObjects.cutIsOpt;
            return s;
        }

        private static bool FiniteObjective(double value)
        {
            return !double.IsNaN(value) && !double.IsInfinity(value) && Math.Abs(value) < 1e300;
        }

        private static void ValidateFinalSolution(Generic.Instance instance, ParameterSet parameters, double scale, Solution s)
        {
            if (s.Y == null)
            {
                s.ValidationStatus = "NoIncumbent";
                s.ObjectiveValue = double.NaN;
                return;
            }

            double[] y = s.Y.ToArray();
            for (int j = 0; j < y.Length; j++)
            {
                if (y[j] < 1e-7)
                    y[j] = 0;
                else if (y[j] > 1 - 1e-7)
                    y[j] = 1;
            }

            double recourse = 0.0;
            var timer = System.Diagnostics.Stopwatch.StartNew();
            bool valid = true;
            for (int k = 0; k < instance.K; k++)
            {
                try
                {
#if ASSIGNMENT_ORACLE
                    if (instance.SName == SingleUflp.Tag)
                    {
                        recourse = SingleUflp.ValidateInteger(instance, y);
                        MechanismAudit.Emit("aggregate_validation", new { kind = "independent_integer_assignment", customers = ((FL.Instance)instance.CInstance).I.Length, recourse });
                        continue;
                    }

#endif
                    // Never reuse the mutable model/cache used by MW line search.
                    using var exact = new PSep(instance, k, true, y, 30.0);
                    var result = exact.Separate(y, 1.0, out double[] rc, true);
                    if (result == null || exact.LastStatus != Cplex.Status.Optimal || result.Pi0 <= 0 || !FiniteObjective(result.YObjValue))
                    {
                        s.ValidationStatus = "Subproblem_" + exact.LastStatus;
                        valid = false;
                        break;
                    }

                    recourse += instance.Blocks[k].P * result.YObjValue;
                }
                catch (System.Exception ex)
                {
                    s.ValidationStatus = "Error_" + ex.GetType().Name;
                    valid = false;
                    break;
                }
            }

            s.FinalValidationTime = timer.Elapsed.TotalSeconds;
            if (!valid)
            {
                s.ObjectiveValue = double.NaN;
                s.Gap = double.NaN;
                return;
            }

            double fixedCost = instance.f == null ? 0.0 : instance.f.Prod(y);
#if NETWORK
            double validated = instance.ObjectiveConstant + scale * (fixedCost + recourse);
#else
            double validated = scale * (fixedCost + recourse);
#endif
            s.ValidatedObjectiveValue = validated;
            if (!FiniteObjective(validated))
            {
                s.ValidationStatus = "InvalidObjective";
                s.ObjectiveValue = s.Gap = double.NaN;
                return;
            }

            double validationGap = Math.Max(0.0, (validated - s.MasterObjectiveValue) / (1e-10 + Math.Abs(validated)));
            s.ValidationGap = validationGap;
            s.ObjectiveValue = validated;
            s.ValidationStatus = "Validated";
            s.Gap = FiniteObjective(s.BestBound) ? Math.Max(0.0, (validated - s.BestBound) / (1e-10 + Math.Abs(validated))) : double.NaN;
        }

        // ============================================================
        // 经典 Cutting Plane (CP) 模式
        //   主问题以 LP 松弛求解 (y∈[0,1] 连续), 不安装任何 callback,
        //   显式循环: solve LP → 调用与 BBC 完全相同的分离例程 → 加割 → 重解.
        //   目标: 在同一分离/加割机制下, 把不同割类型 (经典 / 深度 / 黎曼)
        //         的"切平面强度"剥离出整数搜索的影响, 直接对比.
        // ============================================================
        public static Solution SolveCP(Generic.Instance instance, ParameterSet parameters)
        {
            // ---- 子问题构造 (与 Solve 一致) ----
            Generic.Benders.SP[] sps = new Generic.Benders.SP[instance.K];
            for (int k = 0; k < instance.K; k++)
            {
                sps[k] = new Generic.Benders.SP(instance, k, (parameters.SR.IsGP() || parameters.SR == SR.RP) ? CT.C : parameters.CT, parameters.p, parameters.CompInf, parameters.FCB, parameters.TauBased, false, parameters.W0);
            }

            // ---- 缩放与初始投影点 (与 Solve 一致) ----
            List<Generic.Benders.CInf>[] incs = null;
            double[] intq = null;
            double scale = 1;
            if (parameters.CT == CT.MW || parameters.CT == CT.CW || parameters.CT == CT.HMW || parameters.CT == CT.HCW || parameters.Scale == Scale.Max || parameters.Scale == Scale.Mean || (parameters.InPOC && parameters.CT != CT.MIS && parameters.CT != CT.HMIS))
            {
                incs = new List<Generic.Benders.CInf>[instance.K];
                intq = new double[instance.K];
                double[] ecs = new double[instance.K];
                for (int k = 0; k < instance.K; k++)
                {
                    var ci = sps[k].SeparateP(k, parameters.CY, double.NaN, true, true, 1e-6, parameters.ReSol, out double obj_k, out double time_k, out bool red_k);
                    incs[k] = new List<Generic.Benders.CInf>
                    {
                        ci
                    };
                    intq[k] = obj_k;
                    ecs[k] = 1;
                    if (instance.Blocks[k].f == null)
                    {
                        if (parameters.Scale == Scale.Max)
                            ecs[k] = instance.BV.Max(j => Math.Abs(incs[k][0].Y[j]));
                        if (parameters.Scale == Scale.Mean)
                            ecs[k] = instance.BV.Average(j => Math.Abs(incs[k][0].Y[j]));
                    }
                    else
                    {
                        if (parameters.Scale == Scale.Max)
                            ecs[k] = instance.BV.Max(j => Math.Abs(instance.Blocks[k].f[j] - incs[k][0].Y[j]));
                        if (parameters.Scale == Scale.Mean)
                            ecs[k] = instance.BV.Average(j => Math.Abs(instance.Blocks[k].f[j] - incs[k][0].Y[j]));
                    }
                }

                scale = ecs.Average();
#if NETWORK
                if (!double.IsFinite(scale) || scale <= 1e-15)
                    scale = 1;
#endif
            }

            if (parameters.Scale == Scale.YfMean)
            {
                double[] ecs = new double[instance.K];
                for (int k = 0; k < instance.K; k++)
                    ecs[k] = instance.BV.Average(j => Math.Abs(instance.Blocks[k].f[j]));
                scale = ecs.Average();
#if NETWORK
                if (!double.IsFinite(scale) || scale <= 1e-15)
                    scale = 1;
#endif
            }

            if (incs != null)
                for (int k = 0; k < instance.K; k++)
                    incs[k][0].Scale(scale);
            instance.UpdateObj(scale);
            for (int k = 0; k < instance.K; k++)
            {
                if (intq != null)
                {
                    intq[k] /= scale;
                    sps[k].Intqf = sps[k].Intq = intq[k];
                    if (instance.Blocks[k].f != null)
                        sps[k].Intqf += instance.Blocks[k].f.Prod(parameters.CY);
                    sps[k].Inty = parameters.CY.ToArray();
                }

                sps[k].ResetKPP();
            }

            if (parameters.SR == SR.Su || parameters.SR == SR.Generic)
            {
                for (int k = 0; k < instance.K; k++)
                    sps[k].Setup();
            }

            // ---- 主问题: y 松弛为 [0,1] 连续, 不装 callback ----
            Master master = new Master(instance, scale, parameters.InPOC ? incs : null, /*relax=*/ true);
            master.cplex.SetParam(Cplex.Param.Preprocessing.Presolve, false);
            master.cplex.SetParam(Cplex.Param.Threads, 1);
#if NETWORK_SEED
            if (instance.MasterRandomSeed.HasValue)
                master.cplex.SetParam(Cplex.Param.RandomSeed, instance.MasterRandomSeed.Value);
#endif
            // LP 求解, 用对偶单纯形保证暖启动有效
            master.cplex.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Dual);
            if (parameters.Tlim > 0)
                master.cplex.SetParam(Cplex.Param.TimeLimit, parameters.Tlim);
            // ---- 度量初始化 (与 Solve 一致, 黎曼割需要) ----
            double th1 = 1e-6, th2 = 1e-8;
            if (parameters.CT == CT.C || parameters.CT == CT.HC)
                parameters.VR = 1;
            SharedObjects sharedObjects = new SharedObjects(instance.BV.Length, instance.K);
            double rLambda = parameters.RiemannLambda;
            if (parameters.CT == CT.RiemannLp || parameters.CT == CT.RiemannL1 || parameters.CT == CT.RiemannLI)
#if COMPACT_DIAGONAL
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda, parameters.DirectDiagonalRiemann);
#else
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda);
#endif
            else if (parameters.CT == CT.RiemannED)
                sharedObjects.riemannMetric = new Generic.Benders.ExponentialDecayMetric(1 + instance.BV.Length, decayFactor: 0.95);
            else if (parameters.CT == CT.RiemannSW)
                sharedObjects.riemannMetric = new Generic.Benders.SlidingWindowMetric(1 + instance.BV.Length);
            else if (parameters.CT == CT.RiemannCC)
                sharedObjects.riemannMetric = new Generic.Benders.ConditionControlledMetric(1 + instance.BV.Length, conditionNumber: 1000.0, frequency: 5);
            else if (parameters.CT == CT.RiemannAD)
                sharedObjects.riemannMetric = new Generic.Benders.AdaptiveDecayMetric(1 + instance.BV.Length, maxDecay: 0.98, targetCondition: 1e6);
            else if (parameters.CT == CT.RiemannNorm)
#if COMPACT_DIAGONAL
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda, parameters.DirectDiagonalRiemann);
#else
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda);
#endif
            else if (parameters.CT == CT.QRiemannNorm)
                sharedObjects.riemannMetric = new Generic.Benders.QualityAwareRiemannianMetric(1 + instance.BV.Length, rLambda);
            // H-历史诱导线性割
            else if (parameters.CT.IsHistoryLinear())
#if COMPACT_DIAGONAL
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda, parameters.DirectDiagonalRiemann);
#else
                sharedObjects.riemannMetric = new Generic.Benders.RiemannianMetric(1 + instance.BV.Length, rLambda);
#endif
            if (sharedObjects.riemannMetric != null)
            {
                sharedObjects.riemannMetric.DiagonalOnly = parameters.DiagRiemann;
                sharedObjects.riemannMetric.StoreDiagonalOnly = parameters.DirectDiagonalRiemann;
                sharedObjects.riemannMetric.NormalizeHistoryNormals = parameters.NormalizeRiemannHistoryNormals;
                sharedObjects.riemannMetric.MaxCondition = parameters.RiemannMaxCond;
                sharedObjects.riemannMetric.ViolationScale = parameters.RiemannViolationScale;
            }

            // ---- CP 主循环 ----
            Solution s = new Solution
            {
                CPLowerBounds = new List<double>(),
                CPCutsPerIter = new List<int>(),
                CPIterTimes = new List<double>(),
            };
            int maxIter = parameters.CPMaxIter > 0 ? parameters.CPMaxIter : 200;
            double tol = parameters.CPTol > 0 ? parameters.CPTol : 1e-6;
            int stallNeed = parameters.CPStallIter > 0 ? parameters.CPStallIter : 3;
            Generic.MPProM mppc = null;
            double lpi0 = -1;
            const double pi0_max = 1.0;
            double prevLB = double.NegativeInfinity;
            int stallCount = 0;
            string termReason = "MaxIter";
            var startT = master.cplex.GetCplexTime();
            sharedObjects.StartHardTimer(parameters.Tlim);
            for (int iter = 0; iter < maxIter; iter++)
            {
                if (sharedObjects.IsHardTimeLimitReached())
                {
                    termReason = "TimeLimit";
                    break;
                }

                sharedObjects.callbackCount = iter; // 复用计数器, 让法向量记录的 iteration 字段有意义
                bool ok;
                try
                {
                    ok = master.cplex.Solve();
                }
                catch (System.Exception ex)
                {
                    Console.WriteLine("  [CP] master LP solve threw: " + ex.Message);
                    termReason = "Infeasible";
                    break;
                }

                if (!ok)
                {
                    termReason = "Infeasible";
                    break;
                }

                double lb = master.cplex.GetObjValue();
                double[] soly = master.cplex.GetValues(master.y);
                double[] sole = master.cplex.GetValues(master.e);
                double elapsed = master.cplex.GetCplexTime() - startT;
                s.CPLowerBounds.Add(lb);
                s.CPIterTimes.Add(elapsed);
                // 时间限制
                if (parameters.Tlim > 0 && elapsed >= parameters.Tlim)
                {
                    termReason = "TimeLimit";
                    s.CPCutsPerIter.Add(0);
                    break;
                }

                // 调用与 BBC 一致的分离例程 (CT 决定割形态)
                List<IRange> cuts;
                try
                {
                    cuts = HandleSeparation(sharedObjects, instance, parameters, /*node_depth=*/
                    0, /*gap=*/ 0.0, sole, soly, sps, ref mppc, master, ref lpi0, pi0_max, th1, th2);
                }
                catch (System.Exception ex)
                {
                    Console.WriteLine("  [CP] separation threw: " + ex.Message);
                    s.CPCutsPerIter.Add(0);
                    termReason = "Infeasible";
                    break;
                }

                if (sharedObjects.IsHardTimeLimitReached())
                {
                    sharedObjects.ClearPendingMetricCuts();
                    s.CPCutsPerIter.Add(0);
                    termReason = "TimeLimit";
                    break;
                }

                int added = 0;
                if (cuts != null)
                {
                    foreach (IRange cut in cuts)
                    {
                        if (cut == null)
                            continue;
                        master.cplex.Add(cut);
                        master.Cuts.Add(cut);
                        added++;
                    }
                }

                s.CPCutsPerIter.Add(added);
                sharedObjects.cutsAddedTotal += added;
                if (added > 0)
                    sharedObjects.CommitPendingMetricCuts();
                else
                    sharedObjects.ClearPendingMetricCuts();
                if (parameters.CPVerbose)
                    Console.WriteLine(string.Format("  [CP] iter={0,3}  LB={1,14:F4}  +cuts={2,3}  t={3,7:F2}s", iter, lb, added, elapsed));
                // 收敛判据 1: 无新增有效割 → 已收敛 (LP 最优 = 真实 BD 下界)
                if (added == 0)
                {
                    termReason = "Converged";
                    break;
                }

                // 收敛判据 2: 连续 stallNeed 轮 LB 相对改进 < tol → 停滞
                double denom = Math.Max(1.0, Math.Abs(lb));
                if (iter > 0 && (lb - prevLB) / denom < tol)
                {
                    stallCount++;
                    if (stallCount >= stallNeed)
                    {
                        termReason = "Stall";
                        break;
                    }
                }
                else
                {
                    stallCount = 0;
                }

                prevLB = lb;
            }

            // ---- 收尾: 取最后一次 LP 解作为 CP 输出 ----
            s.Time = sharedObjects.ElapsedWallSeconds();
            try
            {
                if (master.cplex.Solve())
                {
                    s.ObjectiveValue = master.cplex.GetObjValue();
                    s.Y = master.cplex.GetValues(master.y);
                    s.E = master.cplex.GetValues(master.e);
                }
                else if (s.CPLowerBounds.Count > 0)
                {
                    s.ObjectiveValue = s.CPLowerBounds[s.CPLowerBounds.Count - 1];
                }

                s.Status = master.cplex.GetStatus();
            }
            catch
            {
                if (s.CPLowerBounds.Count > 0)
                    s.ObjectiveValue = s.CPLowerBounds[s.CPLowerBounds.Count - 1];
            }

            // CP 没有 UB; Gap 在比较脚本里按 (UB_baseline - LB) / UB_baseline 计算
            s.Gap = 0;
            s.CPIterations = s.CPLowerBounds.Count;
            s.CPTermReason = termReason;
            int cf = 0, co = 0;
            for (int k = 0; k < instance.K; k++)
            {
                cf += sps[k].CallsFeas;
                co += sps[k].CallsOpt;
            }

            s.CF = cf;
            s.CO = co;
            s.UserCuts = sharedObjects.cutsAddedTotal;
            s.CutNormals = sharedObjects.cutNormals;
            s.CutIterations = sharedObjects.cutIterations;
            s.CutIsOpt = sharedObjects.cutIsOpt;
            // 清理
            for (int k = 0; k < instance.K; k++)
                sps[k].Dispose();
            if (mppc != null)
                mppc.Dispose();
            master.Dispose();
            Console.WriteLine(string.Format("  [CP-{0}] iters={1}, cutsAdded={2}, finalLB={3:F4}, t={4:F2}s, term={5}", parameters.CT, s.CPIterations, sharedObjects.cutsAddedTotal, s.ObjectiveValue, s.Time, termReason));
            return s;
        }
    }

    public class Solution
    {
        public double Time { get; set; }
        public double ObjectiveValue { get; set; }
        public double MasterObjectiveValue { get; set; }
        public double ValidatedObjectiveValue { get; set; }
        public double ValidationGap { get; set; }
        public double FinalValidationTime { get; set; }
        public double BestBound { get; set; } = double.NaN;
        public double SolverGap { get; set; } = double.NaN;
        public string SolverStatus { get; set; } = "Unknown";
        public string ValidationStatus { get; set; } = "NotRun";
        public bool HitTimeLimit { get; set; }
        public int ActualCutsAdded { get; set; }
        public int ExactCheckCalls { get; set; }
        public int ExactCheckCuts { get; set; }
        public double ExactCheckTime { get; set; }
        public int UserCuts { get; set; }
        public int CF { get; set; }
        public int CO { get; set; }
        public double Gap { get; set; }
        public Cplex.Status Status { get; set; }
        public double[] E { get; set; }
        public double[] Y { get; set; }
        // 法向量诊断
        public List<double[]> CutNormals { get; set; }
        public List<int> CutIterations { get; set; }
        public List<bool> CutIsOpt { get; set; }
        // ===== CP (Cutting Plane) 模式诊断字段 =====
        /// <summary>CP 模式总迭代轮数 (= LP 求解次数).</summary>
        public int CPIterations { get; set; }
        /// <summary>每轮 LP 下界轨迹.</summary>
        public List<double> CPLowerBounds { get; set; }
        /// <summary>每轮新增的有效切平面数量.</summary>
        public List<int> CPCutsPerIter { get; set; }
        /// <summary>每轮累计求解时间 (秒).</summary>
        public List<double> CPIterTimes { get; set; }
        /// <summary>CP 终止原因: "Converged" / "Stall" / "MaxIter" / "TimeLimit" / "Infeasible".</summary>
        public string CPTermReason { get; set; }
    }
}
