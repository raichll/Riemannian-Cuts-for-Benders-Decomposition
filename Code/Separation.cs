// Candidate generation and ranking, including the shared projection loop.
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
        // 静态诊断计数器（在 SeparateG / HandleSeparation 中使用）
        [ThreadStatic]
        public static double _diagSeparateTime;
        [ThreadStatic]
        public static double _diagProjectTime;
        [ThreadStatic]
        public static int _diagProjectCount;
        [ThreadStatic]
        public static double _diagModelBuildTime;
        public static Generic.Benders.SSol[] Separate(Generic.Instance instance, Generic.Benders.SP[] sps, CT ct, double[] sole, double[] soly, bool is_rn, List<int> KS, List<int> Ks, bool pass_feas, SR sr, int cpk, int max_oc, double gcw, ref Generic.MPProM mppc, bool resol, bool tsvi1, bool tsvi2, bool tskp, bool apc, bool f_norm, double pi0_max, double lpi0, double th, bool comb, Generic.Benders.RiemannianMetric riemannMetric, bool diagRiemann, out double bd_obj, out double bpi0, out List<Generic.Benders.CInf>[] ci)
        {
            Generic.Benders.SSol[] dsol = null;
            ci = null;
            bd_obj = 0;
            double[] yp = null;
            if (Ks == null)
                Ks = Enumerable.Range(0, instance.K).ToList();
            if (ct.Projective())
            {
                List<int> Ksr = null;
                if (KS == null)
                    KS = Ks;
                else
                    Ksr = Ks.Except(KS).ToList();
                int _K = KS.Count;
                List<Generic.Benders.CInf>[] cis;
                if (sr.IsGP())
                {
                    cis = SeparateG(instance, sps, ct, sole, soly, KS, pass_feas, sr, max_oc, cpk, gcw, ref mppc, th, resol, riemannMetric, diagRiemann, out yp, out bd_obj, out bpi0);
                }
                else if (sr == SR.PrS)
                {
                    cis = SeparatePS(instance, sps, sole, soly, KS, pass_feas, tsvi1, tsvi2, tskp, f_norm, th, out yp, out bd_obj, out bpi0);
                }
                else if (sr == SR.PrLS)
                {
                    bpi0 = 1;
                    if (KS.Count == instance.K)
                    {
                        cis = SeparatePLS(instance, sps, sole, soly, false, pass_feas ? 2 : -1, pass_feas, th, resol, false, out bd_obj, out yp);
                    }
                    else
                    {
                        cis = SeparatePLS(instance, sps, sole, soly, KS, 0, false, th, resol, false, out bd_obj, out yp);
                    }

                    if (cis != null && cpk > 0)
                        for (int _k = 0; _k < _K; _k++)
                            if (cis[_k] != null && cis[_k].Count > cpk)
                                cis[_k] = cis[_k].GetRange(cis[_k].Count - cpk, cpk);
                }
                else
                {
                    bd_obj = 0;
                    bpi0 = 0;
                    cis = new List<Generic.Benders.CInf>[_K];
                    double[][] yps = new double[_K][];
                    double prbs = 0;
                    for (int _k = 0; _k < _K; _k++)
                    {
                        int k = KS[_k];
                        var sol_k = sps[k].Separate(soly, sole[k], -1, resol, out yps[_k]);
                        if (sol_k == null)
                            throw new InvalidOperationException("Separation failed for " + ct + "; no certificate was returned.");
                        bpi0 += sol_k.Pi0;
                        bd_obj = Math.Max(bd_obj, sol_k.ObjValue);
                        cis[_k] = new List<Generic.Benders.CInf>
                        {
                            sol_k.ToCInf(instance, k)
                        };
                        // H-历史诱导割: 用刚生成的 cut 更新 y 空间 RiemannianMetric (累积历史)
                        // ct 在 Solve 入口已被映射回 base, 用 HCutContext.IsActive 判断 H-身份
                        if (yps[_k] != null)
                        {
                            if (yp == null)
                                yp = yps[_k].Times(instance.Blocks[k].P);
                            else
                                foreach (int j in instance.BV)
                                    yp[j] += yps[_k][j] * instance.Blocks[k].P;
                            prbs += instance.Blocks[k].P;
                        }

                        if (pass_feas && sol_k.Pi0 == 0)
                            break;
                    }

                    bpi0 /= _K;
                    if (prbs > 0)
                        yp = yp.Times(1 / prbs);
                }

                if (cis != null)
                {
                    ci = new List<Generic.Benders.CInf>[instance.K];
                    for (int _k = 0; _k < _K; _k++)
                    {
                        int k = KS[_k];
                        ci[k] = cis[_k];
                    }
                }

                if (Ksr != null && Ksr.Count > 0 && yp != null)
                {
                    double yd = -1;
                    foreach (int k in Ksr)
                    {
                        Generic.Benders.CInf cut_k = sps[k].SeparateP(k, yp, (ct == CT.MW || ct == CT.HMW) ? bd_obj + 1 : double.NaN, true, true, th, resol, out double objk, out double time_k, out bool red_k);
                        if (objk - sole[k] > th)
                            ci[k] = new List<Generic.Benders.CInf>
                            {
                                cut_k
                            };
                        else
                        {
                            if (yd == -1)
                            {
                                yd = 0;
                                foreach (int j in instance.BV)
                                    yd += Math.Abs(yp[j] - soly[j]);
                            }

                            if (yd > 1e-6)
                            {
                                cut_k = sps[k].SeparateP(k, soly, (ct == CT.MW || ct == CT.HMW) ? 1 : double.NaN, true, true, th, resol, out objk, out time_k, out red_k);
                                if (objk - sole[k] > th)
                                    ci[k] = new List<Generic.Benders.CInf>
                                    {
                                        cut_k
                                    };
                            }
                        }

                        if (cut_k.E == 0 && pass_feas)
                            break;
                    }
                }

                if (yp != null && apc && instance.CY != null && gcw > 0)
                {
                    double[] ypo = yp.ToArray();
                    foreach (int j in instance.BV)
                    {
                        if (ypo[j] > 1)
                            ypo[j] = 1;
                        if (ypo[j] < 0)
                            ypo[j] = 0;
                        ypo[j] = gcw * instance.CY[j] + (1 - gcw) * ypo[j];
                    }

                    foreach (int k in Ks)
                    {
                        Generic.Benders.CInf cut_k = sps[k].SeparateP(k, ypo, double.NaN, true, true, th, resol, out double objk, out double time_k, out bool red_k);
                        if (objk - sole[k] > th)
                        {
                            if (ci[k] == null)
                                ci[k] = new List<Generic.Benders.CInf>
                                {
                                    cut_k
                                };
                            else
                                ci[k].Add(cut_k);
                        }

                        if (cut_k.E == 0 && pass_feas)
                            break;
                    }
                }
            }
            else
            {
                if (sr == SR.Su)
                {
                    dsol = SeparateSu(instance, sps, ct, sole, soly, resol, pi0_max, lpi0, out bd_obj, out bpi0);
                }
                else if (sr == SR.RP)
                {
                    ci = SeparateRP(instance, sps, sole, soly, out bd_obj, out bpi0);
                }
                else if (sr == SR.PrS)
                {
                    var ci_Ks = SeparatePS(instance, sps, sole, soly, Ks, pass_feas, tsvi1, tsvi2, tskp, f_norm, th, out yp, out bd_obj, out bpi0);
                    ci = new List<Generic.Benders.CInf>[instance.K];
                    for (int _k = 0; _k < Ks.Count; _k++)
                        ci[Ks[_k]] = ci_Ks[_k];
                }
                else if (sr.IsGP() && (ct == CT.C || ct == CT.HC))
                {
                    var ci_Ks = SeparateG(instance, sps, ct, sole, soly, null, pass_feas, sr, 1, 1, gcw, ref mppc, th, resol, riemannMetric, diagRiemann, out yp, out bd_obj, out bpi0);
                    ci = new List<Generic.Benders.CInf>[instance.K];
                    for (int _k = 0; _k < Ks.Count; _k++)
                        ci[Ks[_k]] = ci_Ks[_k];
                }
                else
                {
                    bd_obj = 0;
                    bpi0 = 0;
                    dsol = new Generic.Benders.SSol[instance.K];
                    foreach (int k in Ks)
                    {
                        dsol[k] = sps[k].Separate(soly, sole[k], -1, resol, out double[] y_proj);
                        if (dsol[k] == null)
                            continue;
                        bpi0 += dsol[k].Pi0;
                        bd_obj += dsol[k].ObjValue;
                        // H-历史诱导割 (HC/HMIS 走非 projective 路径): 更新 y 空间度量
                        // ct 在 Solve 入口已被映射回 base, 用 HCutContext.IsActive 判断 H-身份
                        if (pass_feas && dsol[k].Pi0 == 0)
                            break;
                    }

                    bpi0 /= Ks.Count;
                }
            }

            if (dsol != null)
            {
                for (int k = 0; k < instance.K; k++)
                {
                    if (dsol[k] == null)
                        continue;
                    if (dsol[k].Pi0 > 0)
                        sps[k].CallsOpt++;
                    else
                        sps[k].CallsFeas++;
                }
            }
            else
            {
                double[] cut_types = Enumerable.Repeat(double.MinValue, instance.K).ToArray();
                if (ci != null)
                {
                    for (int k = 0; k < instance.K; k++)
                    {
                        if (ci[k] == null)
                            continue;
                        cut_types[k] = Math.Max(cut_types[k], ci[k].Max(c => c.E));
                    }
                }

                for (int k = 0; k < instance.K; k++)
                {
                    if (cut_types[k] < 0)
                        continue;
                    if (cut_types[k] > 0)
                        sps[k].CallsOpt++;
                    else
                        sps[k].CallsFeas++;
                    if (comb)
                    {
                        throw new System.NotImplementedException("Not implemented");
                    }
                }
            }

            return dsol;
        }

        private static double ReadEnvDouble(string name, double fallback)
        {
            string value = Environment.GetEnvironmentVariable(name);
            if (string.IsNullOrWhiteSpace(value))
                return fallback;
            return double.TryParse(value, out double parsed) ? parsed : fallback;
        }

        public static List<Generic.Benders.CInf>[] SeparateG(Generic.Instance instance, Generic.Benders.SP[] sps, CT ct, double[] sole, double[] soly, List<int> Ks, bool pass_feas, SR sr, int moc, int gc, double gcw, ref Generic.MPProM mppc, double th, bool resol, Generic.Benders.RiemannianMetric riemannMetric, bool diagRiemann, out double[] yp, out double dual_obj, out double bpi0)
        {
            if (Ks == null)
                Ks = Enumerable.Range(0, instance.K).ToList();
            if (moc == -2)
            {
                moc = (int)(0.5 * Math.Sqrt(instance.BV.Length));
                if (sr == SR.GPS)
                    moc *= instance.K;
            }

            dual_obj = 0;
            bpi0 = 1;
            ct.GetPQ(out int p, out int q);
            if (p < 0)
                throw new System.ArgumentException();
            double denoise = q == 2 ? 1e-7 : 0;
            int _K = Ks.Count;
            List<Generic.Benders.CInf>[] cis = new List<Generic.Benders.CInf>[_K];
            bool inf = false;
            if (sr == SR.GPC || sr == SR.GPS)
            {
                double[] ty = soly;
                double[] te = new double[Ks.Count];
                for (int _k = 0; _k < Ks.Count; _k++)
                {
                    int k = Ks[_k];
                    te[_k] = sole[k];
                    if (instance.Blocks[k].f != null)
                        te[_k] += ty.Prod(instance.Blocks[k].f);
                }

                double[] tiy = ty.ToArray();
                double[] tie = te.ToArray();
                int _h = 0;
                if (mppc != null)
                {
                    mppc.ClearCuts(null, te);
                    mppc.UpdatePoint(ty, te);
                }

                List<Generic.Benders.CInf>[] cs = Ks.Select(k => new List<Generic.Benders.CInf>()).ToArray();
                double d_UB = double.MaxValue;
                double d_LB = 0;
                yp = ty.ToArray();
                double[] ep = te.ToArray();
                Generic.Benders.CInf[] mcs = null;
                double[][] mcd = null;
                dual_obj = 0;
                bpi0 = 0;
                int oc = 0;
                while (true)
                {
                    if (denoise > 0)
                    {
                        foreach (int j in instance.BV)
                        {
                            if (tiy[j] <= denoise)
                                tiy[j] = 0;
                            else if (tiy[j] > 1 - denoise)
                                tiy[j] = 1;
                        }
                    }

#if NETWORK
                    if (th > 0 && !instance.ExactOraclePoints)
#else
                    if (th > 0)
#endif
                    {
                        foreach (int j in instance.BV)
                        {
                            if (tiy[j] <= th)
                                tiy[j] = th;
                        }
                    }

                    bool[] stred = new bool[_K];
                    double[] stobj_fy = new double[_K];
                    Generic.Benders.CInf[] ci = new Generic.Benders.CInf[_K];
                    for (int _k = 0; _k < _K; _k++)
                    {
                        int k = Ks[_k];
                        ci[_k] = sps[k].SeparateP(k, tiy, double.NaN, true, true, th, resol, out double stobj, out double sttime, out stred[_k]);
                        oc++;
                        if (stred[_k] && ci[_k].ContainsF)
                        {
                            break;
                        }

                        ci[_k].IncludeF(ci[_k].E > 0 ? 1 : 0, instance.Blocks[k].f);
                        cs[_k].Add(ci[_k]);
                        stobj_fy[_k] = stobj;
                        if (ci[_k].E > 0 && instance.Blocks[k].f != null)
                        {
                            stobj_fy[_k] += tiy.Prod(instance.Blocks[k].f);
                        }

                        if (ci[_k].E == 0 && pass_feas)
                            break;
                        if (q == 0)
                        {
                            dual_obj += stobj_fy[_k] - ci[_k].E * tie[_k];
                            bpi0 += ci[_k].E > 0 ? 1 : 0;
                        }
                        else if (oc > moc)
                        {
                            break;
                        }
                    }

                    if (q == 0)
                        break;
                    double cd;
                    double[] pi0s, nycs;
                    if (riemannMetric != null)
                    {
                        // 黎曼割
                        cd = Generic.Benders.CInf.GetAggregatedDistanceToRiemannian(ci, ty, te, riemannMetric, out pi0s, out nycs);
                    }
                    else
                    {
                        // 原有的深度割
                        cd = Generic.Benders.CInf.GetAggregatedDistanceTo(ci, ty, te, p, out pi0s, out nycs);
                    }

                    bool terminate = false;
                    bool all_sat = true;
                    for (int _k = 0; _k < _K; _k++)
                    {
                        if (ci[_k] == null)
                            continue;
                        if (ci[_k].LHS(ty, te[_k]) < ci[_k].RHS - 1e-6)
                            all_sat = false;
                    }

                    if (all_sat)
                        terminate = true;
                    List<double> delta = new List<double>();
                    if (sr == SR.GPS)
                    {
                        double de = 0;
                        for (int _k = 0; _k < _K; _k++)
                        {
                            if (ci[_k] == null)
                            {
                                de = double.MaxValue;
                                break;
                            }

                            int k = Ks[_k];
                            de += instance.Blocks[k].P * (stobj_fy[_k] - te[_k]);
                        }

                        if (de > 0)
                            delta.Add(Math.Abs(de));
                    }
                    else
                    {
                        for (int _k = 0; _k < _K; _k++)
                        {
                            if (ci[_k] == null)
                                continue;
                            double de = stobj_fy[_k] - te[_k];
                            if (de > 0)
                                delta.Add(Math.Abs(de));
                        }
                    }

                    foreach (int j in instance.BV)
                        delta.Add(Math.Abs(ty[j] - tiy[j]));
                    double dist = delta[0];
                    if (q == 1)
                        dist = delta.Sum();
                    else if (q == int.MaxValue)
                        dist = delta.Max();
                    else if (q == 2)
                        dist = Math.Sqrt(delta.Sum(d => d * d));
                    if (dist < d_UB)
                    {
                        d_UB = dist;
                    }

                    if (mppc == null)
                    {
                        mppc = new Generic.MPProM(instance, Ks, ci, ty, te, q, sr == SR.GPS, true, true, denoise);
                    }
                    else
                    {
                        for (int _k = 0; _k < _K; _k++)
                        {
                            if (ci[_k] == null)
                                continue;
                            mppc.AddCut(ci[_k], _k);
                        }
                    }

                    mcs = mppc.Solve(out double dq, out double tq, out double[] eq, out double[] yq, out mcd, true);
                    if (q == 2 && dq > 0)
                        dq = Math.Sqrt(dq);
                    if (yp == null)
                    {
                        Console.WriteLine("Instance is infeasible!");
                        inf = true;
                        break;
                    }

                    if (dq > d_LB)
                    {
                        d_LB = dq;
                        yp = yq;
                        ep = eq;
                    }
                    else
                    {
                        terminate = true;
                    }

                    double d_gap = (d_UB - d_LB) / (1 + Math.Abs(d_LB));
                    dual_obj = dq;
                    bpi0 = mcs.Sum(c => c == null ? 0 : c.E);
                    if (dq >= 0)
                    {
                        tie = eq;
                        if (gcw > 0)
                        {
                            foreach (int j in instance.BV)
                                tiy[j] = gcw * instance.CY[j] + (1 - gcw) * yq[j];
                        }
                        else
                        {
                            if (tiy.IsEqual(yq, th))
                                terminate = true;
                            tiy = yq;
                        }
                    }

                    if (terminate)
                    {
                        break;
                    }

                    if (dq < 1e-8)
                        break;
                    if (moc >= 0 && oc >= moc)
                        break;
                    if (d_gap < 0.1)
                        break;
                    _h++;
                }

                for (int _k = 0; _k < _K; _k++)
                {
                    int k = Ks[_k];
                    var scis = new List<Generic.Benders.CInf>();
                    if (cs[_k].Count == 1)
                    {
                        for (int i = 0; i < cs[_k].Count; i++)
                        {
                            var ci = cs[_k][i];
                            ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                            scis.Add(ci);
                        }
                    }
                    else
                    {
                        if (mcs != null && gc == 0)
                        {
                            var mc = mcs[_k];
                            double slack_t = mc.LHS(ty, te[_k]) - mc.RHS;
                            double slack_p = mc.LHS(yp, ep[_k]) - mc.RHS;
                            double depth;
                            if (riemannMetric != null)
                            {
                                // 黎曼割 - 根据CT类型选择范数
                                int riemannP = 2; // 默认L2
                                if (ct == CT.RiemannL1)
                                    riemannP = 1;
                                else if (ct == CT.RiemannLI)
                                    riemannP = int.MaxValue;
                                depth = mc.DistanceToRiemannian(ty, te[_k], riemannMetric, riemannP);
                            }
                            else
                            {
                                // 原有的深度割（L1, L2, L∞等）
                                depth = mc.DistanceTo(ty, te[_k], p);
                            }

                            double pi0 = mc.E;
                            mc.RemoveF(pi0, instance.Blocks[k].f);
                            scis.Add(mc);
                            for (int i = 0; i < cs[_k].Count; i++)
                            {
                                var ci = cs[_k][i];
                                ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                            }
                        }
                        else if (mcd != null && gc == int.MaxValue)
                        {
                            for (int i = 0; i < cs[_k].Count; i++)
                            {
                                var ci = cs[_k][i];
                                ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                                if (mcd[_k][i] > 0)
                                    scis.Add(ci);
                            }
                        }
                        else
                        {
                            cis[_k] = new List<Generic.Benders.CInf>();
                            List<double> depths = new List<double>();
                            List<double> eucDepths = new List<double>(); // ← 同时记录欧式深度
                            bool ccp = false;
                            for (int i = 0; i < cs[_k].Count; i++)
                            {
                                var ci = cs[_k][i];
                                double slack_t = ci.LHS(ty, te[_k]) - ci.RHS;
                                double slack_p = ci.LHS(yp, ep[_k]) - ci.RHS;
                                // 两种深度都在 RemoveF 之前计算（此时 ci.Y 未被修改）
                                int riemannP = 2; // 默认L2
                                if (ct == CT.RiemannL1)
                                    riemannP = 1;
                                else if (ct == CT.RiemannLI)
                                    riemannP = int.MaxValue;
                                double rieDepth = ci.DistanceToRiemannian(ty, te[_k], riemannMetric, riemannP);
                                double eucDepth = ci.DistanceTo(ty, te[_k], p);
                                ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                                if (slack_t <= 1e-5 || slack_p <= 1e-5 || cs[_k].Count == 1)
                                {
                                    cis[_k].Add(ci);
                                    depths.Add(rieDepth);
                                    eucDepths.Add(eucDepth);
                                    if (i == 0)
                                        ccp = true;
                                }
                            }

                            var order = Enumerable.Range(0, cis[_k].Count).OrderByDescending(_ => depths[_]).ToList();
                            var eucOrder = Enumerable.Range(0, cis[_k].Count).OrderByDescending(_ => eucDepths[_]).ToList();
                            int maxc = cis[_k].Count;
                            if (gc <= -2 && maxc > -gc)
                                maxc = -gc;
                            else if (gc >= 1 && maxc > gc)
                                maxc = gc;
                            // === 每次排序都输出完整对比日志 ===
                            if (riemannMetric != null)
                            {
                                lock (Generic.Benders.CInf._distLogLock)
                                {
                                    var log = Generic.Benders.CInf.GetDistLog();
                                    double[] diag = riemannMetric.GetDiagonal(3);
                                    log.WriteLine(string.Format("=== RANKING k={0} MetricUpdates={1} M_diag=[{2:E4},{3:E4},{4:E4}] cs_count={5} cis_count={6} gc={7} maxc={8} ===", k, riemannMetric.UpdateCount, diag.Length > 0 ? diag[0] : 0, diag.Length > 1 ? diag[1] : 0, diag.Length > 2 ? diag[2] : 0, cs[_k].Count, cis[_k].Count, gc, maxc));
                                    log.WriteLine("  idx | eucDepth      | rieDepth      | eucRank | rieRank | rieSelected");
                                    for (int idx = 0; idx < cis[_k].Count; idx++)
                                    {
                                        int eucRank = eucOrder.IndexOf(idx);
                                        int rieRank = order.IndexOf(idx);
                                        bool selected = rieRank < maxc;
                                        log.WriteLine(string.Format("  {0,3} | {1,13:E6} | {2,13:E6} | {3,7} | {4,7} | {5}", idx, eucDepths[idx], depths[idx], eucRank, rieRank, selected ? "YES" : "NO"));
                                    }

                                    log.WriteLine(string.Format("  => eucSelected: [{0}]  rieSelected: [{1}]  RANK_DIFFERS: {2}", string.Join(",", eucOrder.Take(maxc)), string.Join(",", order.Take(maxc)), !eucOrder.Take(maxc).SequenceEqual(order.Take(maxc)) ? "YES" : "NO"));
                                    log.Flush();
                                }
                            }

                            // === 日志结束 ===
                            bool ccs = false;
                            for (int c = 0; c < maxc; c++)
                            {
                                scis.Add(cis[_k][order[c]]);
                                if (order[c] == 0)
                                    ccs = true;
                            }

                            if (gc <= -2 && !ccs)
                                scis[maxc - 1] = cis[k][0];
                        }
                    }

                    cis[_k] = scis;
                }
            }
            else
            {
                yp = null;
                double prbs = 0;
                for (int _k = 0; _k < _K; _k++)
                {
                    int k = Ks[_k];
                    double[] ty = soly;
                    double te = sole[k];
                    if (instance.Blocks[k].f != null)
                        te += ty.Prod(instance.Blocks[k].f);
                    double[] tiy = ty.ToArray();
                    double tie = te;
                    int oc = 0;
                    if (sps[k].mpp != null)
                    {
                        sps[k].mpp.ClearCuts(null, te);
                        sps[k].mpp.UpdatePoint(ty, te);
                    }

                    // 黎曼投影模型：持久化 + 增量更新
                    if (sps[k].mppR != null)
                    {
                        long auditObjective = MechanismAudit.Tick();
                        sps[k].mppR.ClearCuts();
                        sps[k].mppR.UpdatePoint(ty, te);
                        sps[k].mppR.UpdateMetric(riemannMetric);
                        MechanismAudit.Cost("objective", auditObjective);
                    }

                    List<Generic.Benders.CInf> pcs = new List<Generic.Benders.CInf>();
                    double d_UB = double.MaxValue;
                    double d_LB = 0;
                    double[] ypr = ty.ToArray();
                    double epr = te;
                    Generic.Benders.CInf mc = null;
                    double[] md = null;
                    while (true)
                    {
                        if (denoise > 0)
                        {
                            foreach (int j in instance.BV)
                            {
                                if (tiy[j] <= denoise)
                                    tiy[j] = 0;
                                else if (tiy[j] > 1 - denoise)
                                    tiy[j] = 1;
                            }
                        }

#if NETWORK
                        if (th > 0 && !instance.ExactOraclePoints)
#else
                        if (th > 0)
#endif
                        {
                            foreach (int j in instance.BV)
                            {
                                if (tiy[j] <= th)
                                    tiy[j] = th;
                            }
                        }

                        var _swSep = System.Diagnostics.Stopwatch.StartNew();
                        long auditSeparate = MechanismAudit.Tick();
                        Generic.Benders.CInf ci = sps[k].SeparateP(k, tiy, double.NaN, true, true, th, resol, out double stobj, out double sttime, out bool stred);
                        _swSep.Stop();
                        _diagSeparateTime += _swSep.Elapsed.TotalSeconds;
                        MechanismAudit.Cost("separate", auditSeparate);
                        oc++;
                        if (stred && ci.ContainsF)
                        {
                            break;
                        }

                        ci.IncludeF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                        pcs.Add(ci);
                        double stobj_fy = stobj;
                        if (ci.E > 0 && instance.Blocks[k].f != null)
                            stobj_fy += tiy.Prod(instance.Blocks[k].f);
                        if (q == 0)
                        {
                            dual_obj = stobj_fy - ci.E * tie;
                            bpi0 = ci.E > 0 ? 1 : 0;
                            break;
                        }

                        bool terminate = false;
                        if (ci.LHS(ty, te) >= ci.RHS - 1e-6)
                        {
                            terminate = true;
                        }

                        List<double> delta = new List<double>
                        {
                            Math.Abs(stobj_fy - te)
                        };
                        foreach (int j in instance.BV)
                            delta.Add(Math.Abs(ty[j] - tiy[j]));
                        double dist = delta[0];
                        if (q == 1)
                            dist = delta.Sum();
                        else if (q == int.MaxValue)
                            dist = delta.Max();
                        else if (q == 2)
                            dist = Math.Sqrt(delta.Sum(d => d * d));
#if FLACP_C
                        if (!StopPolicy.Consistent && dist < d_UB)
#else
                        if ((riemannMetric == null || (MechanismAudit.Enabled && !MechanismAudit.MetricGeneration)) && dist < d_UB)
#endif
                            d_UB = dist;
                        if (riemannMetric != null && (!MechanismAudit.Enabled || MechanismAudit.MetricGeneration))
                        {
                            long auditProject = MechanismAudit.Tick();
                            // 黎曼路径：使用持久化的 MPProRiemann
                            var _swProj = System.Diagnostics.Stopwatch.StartNew();
                            if (sps[k].mppR == null)
                            {
                                sps[k].mppR = new Generic.MPProRiemann(instance, ci, ty, te, riemannMetric, true, true, denoise, normalize: false, diagonalOnly: diagRiemann, maxCond: riemannMetric.MaxCondition);
                                _diagModelBuildTime += _swProj.Elapsed.TotalSeconds;
                            }
                            else
                            {
                                sps[k].mppR.AddCut(ci);
                            }

#if FLACP_C
                            if (StopPolicy.Consistent)
#else
                            // Only an optimality certificate supplies a feasible epigraph point.
                            if (ci.E > 0)
#endif
                            {
#if FLACP_C
                                double upper = sps[k].mppR.PointDistance(ty, te, tiy, stobj_fy);
#else
                                double upper = sps[k].mppR.FeasiblePointDistance(ty, te, tiy, stobj_fy);
#endif
                                if (upper < d_UB)
                                    d_UB = upper;
                            }

                            mc = sps[k].mppR.Solve(out double dq, out double tq, out double eq, out double[] yq, out md, true);
                            _swProj.Stop();
                            _diagProjectTime += _swProj.Elapsed.TotalSeconds;
                            _diagProjectCount++;
                            MechanismAudit.Cost("project", auditProject);
                            if (dq > 0)
                                dq = Math.Sqrt(dq);
                            if (yq == null)
                            {
                                Console.WriteLine("Instance is infeasible!");
                                inf = true;
                                break;
                            }

                            bool lowerStalled = dq <= d_LB;
                            if (dq > d_LB)
                            {
                                d_LB = dq;
                                ypr = yq;
                                epr = eq;
                            }
                            else
                            {
                                terminate = true;
                            }

                            double pi0q = 0;
                            if (ci.E > 0)
                            {
                                pi0q = dq / (stobj - sole[k] * ci.E);
                            }

#if FLACP_C
                            double d_gap = (d_UB - d_LB) / (1 + Math.Abs(d_LB));
#else
                            double d_gap = ProjectionDistanceBounds.RelativeGap(d_UB, d_LB);
#endif
                            MechanismAudit.Inner(k, oc, d_UB, d_LB, d_gap, terminate, moc);
                            dual_obj = dq;
                            bpi0 = pi0q;
                            if (dq >= 0)
                            {
                                tie = eq;
                                if (gcw > 0)
                                {
                                    foreach (int j in instance.BV)
                                        tiy[j] = gcw * instance.CY[j] + (1 - gcw) * yq[j];
                                }
                                else
                                {
                                    if (tiy.IsEqual(yq, th))
                                        terminate = true;
                                    tiy = yq;
                                }
                            }

                            StopPolicy.Observe(k, oc, d_UB, d_LB, d_gap, terminate, lowerStalled, dq, moc);
                            if (terminate)
                            {
                                break;
                            }

                            if (dq < 1e-8)
                                break;
                            if (moc >= 0 && oc >= moc)
                                break;
                            if (StopPolicy.GapStops(d_gap))
                                break;
                        }
                        else
                        {
                            // 欧式路径：原有逻辑
                            long auditProject = MechanismAudit.Tick();
                            var _swProj = System.Diagnostics.Stopwatch.StartNew();
                            if (sps[k].mpp == null)
                            {
                                sps[k].mpp = new Generic.MPPro(instance, ci, ty, te, q, true, true, denoise);
                            }
                            else
                            {
                                sps[k].mpp.AddCut(ci);
                            }

                            mc = sps[k].mpp.Solve(out double dq, out double tq, out double eq, out double[] yq, out md, true);
                            _swProj.Stop();
                            _diagProjectTime += _swProj.Elapsed.TotalSeconds;
                            _diagProjectCount++;
                            MechanismAudit.Cost("project", auditProject);
                            if (q == 2 && dq > 0)
                                dq = Math.Sqrt(dq);
                            if (yq == null)
                            {
                                Console.WriteLine("Instance is infeasible!");
                                inf = true;
                                break;
                            }

                            if (dq > d_LB)
                            {
                                d_LB = dq;
                                ypr = yq;
                                epr = eq;
                            }
                            else
                            {
                                terminate = true;
                            }

                            double pi0q = 0;
                            if (ci.E > 0)
                            {
                                pi0q = dq / (stobj - sole[k] * ci.E);
                            }

                            double d_gap = (d_UB - d_LB) / (1 + Math.Abs(d_LB));
                            MechanismAudit.Inner(k, oc, d_UB, d_LB, d_gap, terminate, moc);
                            dual_obj = dq;
                            bpi0 = pi0q;
                            if (dq >= 0)
                            {
                                tie = eq;
                                if (gcw > 0)
                                {
                                    foreach (int j in instance.BV)
                                        tiy[j] = gcw * instance.CY[j] + (1 - gcw) * yq[j];
                                }
                                else
                                {
                                    if (tiy.IsEqual(yq, th))
                                        terminate = true;
                                    tiy = yq;
                                }
                            }

#if PMEDIAN
                            StopPolicy.Observe(k, oc, d_UB, d_LB, d_gap, terminate, false, dq, moc);
#endif
                            if (terminate)
                            {
                                break;
                            }

                            if (dq < 1e-8)
                                break;
                            if (moc >= 0 && oc >= moc)
                                break;
                            if (d_gap < 0.1)
                                break;
                        }
                    }

                    // mppR 由 sps[k] 管理，不在此处释放
#if PMEDIAN
                    var firstClassicCopy = pcs.Count > 0 ? pcs[0].Clone() : null;
#endif
                    var scis = new List<Generic.Benders.CInf>();
                    if (pcs.Count == 1)
                    {
                        MechanismAudit.Single(k, pcs[0], ty, te, riemannMetric, instance.Blocks[k].f);
                        for (int i = 0; i < pcs.Count; i++)
                        {
                            var ci = pcs[i];
                            ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                            scis.Add(ci);
                        }
                    }
                    else
                    {
                        if (mc != null && gc == 0)
                        {
                            double slack_t = mc.LHS(ty, te) - mc.RHS;
                            double slack_p = mc.LHS(ypr, epr) - mc.RHS;
                            double depth = mc.DistanceTo(ty, te, p);
                            mc.RemoveF(mc.E, instance.Blocks[k].f);
                            scis.Add(mc);
                            for (int i = 0; i < pcs.Count; i++)
                            {
                                var ci = pcs[i];
                                ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                            }
                        }
                        else if (md != null && gc == int.MaxValue)
                        {
                            for (int i = 0; i < pcs.Count; i++)
                            {
                                var ci = pcs[i];
                                ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                                if (md[i] > 0)
                                    scis.Add(ci);
                            }
                        }
                        else
                        {
                            cis[_k] = new List<Generic.Benders.CInf>();
                            List<double> depths = new List<double>();
                            List<double> eucDepths = new List<double>(); // ← 同时记录欧式深度
                            var auditPreNormals = new List<Generic.Benders.CInf>();
                            long auditRanking = MechanismAudit.Tick();
                            bool cc = false;
                            for (int i = 0; i < pcs.Count; i++)
                            {
                                var ci = pcs[i];
                                double slack_t = ci.LHS(ty, te) - ci.RHS;
                                double slack_p = ci.LHS(ypr, epr) - ci.RHS;
                                // 两种深度都在 RemoveF 之前计算（此时 ci.Y 未被修改）
                                double rieDepth;
                                if (riemannMetric != null)
                                {
                                    int riemannP = 2; // 默认L2
                                    if (ct == CT.RiemannL1)
                                        riemannP = 1;
                                    else if (ct == CT.RiemannLI)
                                        riemannP = int.MaxValue;
                                    rieDepth = ci.DistanceToRiemannian(ty, te, riemannMetric, riemannP);
                                }
                                else
                                {
                                    rieDepth = ci.DistanceTo(ty, te, p);
                                }

                                double eucDepth = ci.DistanceTo(ty, te, p);
                                var auditPre = MechanismAudit.Full ? ci.Clone() : null;
                                ci.RemoveF(ci.E > 0 ? 1 : 0, instance.Blocks[k].f);
                                if (slack_t <= 1e-5 || slack_p <= 1e-5 || pcs.Count == 1)
                                {
                                    cis[_k].Add(ci);
                                    depths.Add(rieDepth);
                                    eucDepths.Add(eucDepth);
                                    auditPreNormals.Add(auditPre);
                                    if (i == 0)
                                        cc = true;
                                }
                            }

                            var order = Enumerable.Range(0, cis[_k].Count).OrderByDescending(_ => depths[_]).ToList();
                            var eucOrder = Enumerable.Range(0, cis[_k].Count).OrderByDescending(_ => eucDepths[_]).ToList();
                            int maxc = cis[_k].Count;
                            if (gc <= -2 && maxc > -gc)
                                maxc = -gc;
                            else if (gc >= 1 && maxc > gc)
                                maxc = gc;
                            if (MechanismAudit.Enabled)
                            {
                                MechanismAudit.Cost("ranking", auditRanking);
                                MechanismAudit.Ranking(k, auditPreNormals, cis[_k], eucDepths, depths, eucOrder, order, maxc, pcs.Count);
                                if (!MechanismAudit.MetricRanking)
                                    order = eucOrder;
                            }

                            // === 每次排序都输出完整对比日志（non-GPS路径） ===
                            if (riemannMetric != null && !MechanismAudit.Enabled)
                            {
                                lock (Generic.Benders.CInf._distLogLock)
                                {
                                    var log = Generic.Benders.CInf.GetDistLog();
                                    double[] diag = riemannMetric.GetDiagonal(3);
                                    log.WriteLine(string.Format("=== RANKING(nonGPS) k={0} MetricUpdates={1} M_diag=[{2:E4},{3:E4},{4:E4}] pcs_count={5} cis_count={6} gc={7} maxc={8} ===", k, riemannMetric.UpdateCount, diag.Length > 0 ? diag[0] : 0, diag.Length > 1 ? diag[1] : 0, diag.Length > 2 ? diag[2] : 0, pcs.Count, cis[_k].Count, gc, maxc));
                                    log.WriteLine("  idx | eucDepth      | rieDepth      | eucRank | rieRank | rieSelected");
                                    for (int idx = 0; idx < cis[_k].Count; idx++)
                                    {
                                        int eucRank = eucOrder.IndexOf(idx);
                                        int rieRank = order.IndexOf(idx);
                                        bool selected = rieRank < maxc;
                                        log.WriteLine(string.Format("  {0,3} | {1,13:E6} | {2,13:E6} | {3,7} | {4,7} | {5}", idx, eucDepths[idx], depths[idx], eucRank, rieRank, selected ? "YES" : "NO"));
                                    }

                                    log.WriteLine(string.Format("  => eucSelected: [{0}]  rieSelected: [{1}]  RANK_DIFFERS: {2}", string.Join(",", eucOrder.Take(maxc)), string.Join(",", order.Take(maxc)), !eucOrder.Take(maxc).SequenceEqual(order.Take(maxc)) ? "YES" : "NO"));
                                    log.Flush();
                                }
                            }

                            // === 日志结束 ===
                            bool ccs = false;
                            for (int c = 0; c < maxc; c++)
                            {
                                scis.Add(cis[_k][order[c]]);
                                if (order[c] == 0)
                                    ccs = true;
                            }

                            if (gc <= -2 && !ccs)
                                scis[maxc - 1] = cis[_k][0];
                        }
                    }

#if PMEDIAN
                    if (firstClassicCopy != null)
                    {
                        var compared = pcs.ToList();
                        compared[0] = firstClassicCopy;
                        GroupedSnip.Search(k, compared, scis, ty, te, ypr, epr);
                    }

#endif
                    cis[_k] = scis;
                    if (inf)
                        break;
                    if (yp == null)
                    {
                        yp = ypr.Times(instance.Blocks[k].P);
                    }
                    else
                    {
                        foreach (int j in instance.BV)
                            yp[j] += ypr[j] * instance.Blocks[k].P;
                    }

                    prbs += instance.Blocks[k].P;
                    if (pass_feas && cis[_k][0].E == 0)
                        break;
                }

                if (prbs > 0)
                    yp = yp.Times(1 / prbs);
            }

            return cis;
        }
    }
}
