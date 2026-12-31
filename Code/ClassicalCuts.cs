// Baseline separation and conversion of certificates to master cuts.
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
        internal class LineSegment
        {
            public double intercept;
            public double slope;
            public LineSegment(double i, double s)
            {
                intercept = i;
                slope = s;
            }
        }

        public static Generic.Benders.SSol[] SeparateSu(Generic.Instance instance, Generic.Benders.SP[] sps, CT ct, double[] sole, double[] soly, bool resol, double pi0_max, double lpi0, out double bd_obj, out double bpi0)
        {
            Generic.Benders.SSol[] bd_sol = null;
            double pi0_m = lpi0 >= 0 ? lpi0 : 0.5 * pi0_max;
            double fye = 0;
            for (int k = 0; k < instance.K; k++)
            {
                fye -= sole[k];
            }

            if (fye == 0)
                pi0_m = pi0_max;
            List<Generic.Benders.SSol[]> dsols = new List<Generic.Benders.SSol[]>();
            List<double> pi0s = new List<double>();
            List<double> obj_vals = new List<double>();
            double bst_dual_obj = double.MinValue;
            double bst_pi0 = -1;
            Func<double, double> f = (pi0) =>
            {
                double dual_obj = fye * pi0;
                Generic.Benders.SSol[] dual_sol = new Generic.Benders.SSol[instance.K];
                for (int k = 0; k < instance.K; k++)
                {
                    dual_sol[k] = sps[k].Separate(soly, 0, pi0, resol, out double[] y_projection);
                    if (dual_sol[k] == null)
                        return double.MaxValue;
                    dual_obj += dual_sol[k].YObjValue;
                    dual_sol[k].Pi0 = pi0;
                }

                dsols.Add(dual_sol);
                pi0s.Add(pi0);
                obj_vals.Add(dual_obj);
                if (bst_dual_obj < dual_obj)
                {
                    bst_dual_obj = dual_obj;
                    bd_sol = dual_sol;
                    bst_pi0 = pi0;
                }

                return -dual_obj;
            };
            Func<double, double> g = (pi0) =>
            {
                for (int i = pi0s.Count - 1; i >= 0; i--)
                {
                    if (pi0s[i] == pi0)
                    {
                        double s = fye;
                        for (int k = 0; k < instance.K; k++)
                        {
                            s += dsols[i][k].Pi0SP;
                        }

                        return -s;
                    }
                }

                throw new System.NotImplementedException();
            };
            double __inf = double.MaxValue / 2;
            bool use_sensitivity_ranges = false;
            if (instance.K == 0 && ct != CT.Lp)
            {
                int iteration = 0;
                double last_slope = 0;
                while (true)
                {
                    double ov = f(pi0_m);
                    var dual_sol = dsols.Last();
                    double obj_val = obj_vals.Last();
                    double slope = fye;
                    double[] range_l = new double[instance.K];
                    double[] range_r = new double[instance.K];
                    for (int k = 0; k < instance.K; k++)
                    {
                        slope += dual_sol[k].Pi0SP;
                        range_l[k] = dual_sol[k].Pi0AR[0];
                        range_r[k] = dual_sol[k].Pi0AR[1];
                    }

                    double[] range = new[]
                    {
                        range_l.Average(),
                        range_r.Average()
                    };
                    double new_pi0 = pi0_m;
                    if (slope > 0)
                        new_pi0 = range[1] + 1e-7 * pi0_max;
                    else if (slope < 0)
                        new_pi0 = range[0] - 1e-7 * pi0_max;
                    if (new_pi0 >= (1 - 1e-8) * pi0_max)
                    {
                        new_pi0 = pi0_max;
                    }
                    else if (new_pi0 <= 1e-8 * pi0_max)
                    {
                        new_pi0 = 1e-8 * pi0_max;
                    }

                    if ((iteration > 0 && last_slope * slope <= 0) || Math.Abs(new_pi0 - pi0_m) <= 1e-8 * pi0_max)
                    {
                        break;
                    }

                    if (iteration >= 10 && obj_val > 1e-8)
                        break;
                    pi0_m = new_pi0;
                    last_slope = slope;
                    iteration++;
                }
            }
            else if (instance.K >= 1 && use_sensitivity_ranges)
            {
                int iteration = 0;
                double l = 0, u = pi0_max;
                LineSegment ls_left = new LineSegment(l, __inf);
                LineSegment ls_right = new LineSegment(u, -__inf);
                while (true)
                {
                    if (pi0_m < 0)
                        pi0_m = 0;
                    else if (pi0_m > pi0_max)
                        pi0_m = pi0_max;
                    double ov = f(pi0_m);
                    var dual_sol = dsols.Last();
                    double obj_val = obj_vals.Last();
                    double[] ubs = new double[instance.K], lbs = new double[instance.K];
                    double slope = fye;
                    for (int k = 0; k < instance.K; k++)
                    {
                        if (dual_sol[k].Pi0AR == null)
                        {
                            dual_sol[k].Pi0AR = new[]
                            {
                                pi0_m,
                                pi0_m
                            };
                        }

                        ubs[k] = dual_sol[k].Pi0AR[1];
                        lbs[k] = dual_sol[k].Pi0AR[0];
                        slope += dual_sol[k].Pi0SP;
                    }

                    double range = u - l;
                    double ub = ubs.Max(), lb = lbs.Min();
                    if (slope > 0)
                    {
                        l = ub;
                        if (l > (1 - 1e-8) * pi0_max)
                            l = pi0_max;
                        ls_left.slope = slope;
                        ls_left.intercept = obj_val - slope * pi0_m;
                    }
                    else if (slope < 0)
                    {
                        u = lb;
                        if (u < 1e-8 * pi0_max)
                            u = 0;
                        ls_right.slope = slope;
                        ls_right.intercept = obj_val - slope * pi0_m;
                    }

                    double mid_pi0 = (u + l) / 2;
                    double corner_pi0;
                    double weighted_pi0;
                    double __ub;
                    if (ls_left.slope == __inf)
                    {
                        corner_pi0 = l;
                        weighted_pi0 = l;
                        __ub = ls_right.intercept + corner_pi0 * ls_right.slope;
                    }
                    else if (ls_right.slope == -__inf)
                    {
                        corner_pi0 = u;
                        weighted_pi0 = u;
                        __ub = ls_left.intercept + corner_pi0 * ls_left.slope;
                    }
                    else
                    {
                        corner_pi0 = -(ls_left.intercept - ls_right.intercept) / (ls_left.slope - ls_right.slope);
                        weighted_pi0 = (l * ls_left.slope - u * ls_right.slope) / (ls_left.slope - ls_right.slope);
                        __ub = Math.Max(ls_right.intercept + corner_pi0 * ls_right.slope, ls_left.intercept + corner_pi0 * ls_left.slope);
                    }

                    double new_pi0 = corner_pi0;
                    if (new_pi0 < 0)
                        new_pi0 = 0;
                    else if (new_pi0 > pi0_max)
                        new_pi0 = pi0_max;
                    if (iteration == 1)
                    {
                        if (lpi0 > 0 && Math.Abs(new_pi0 - pi0_m) > 0.1 * pi0_max)
                        {
                            new_pi0 = 0.01 * new_pi0 + (1 - 0.01) * lpi0;
                        }
                    }

                    if (Math.Abs(new_pi0 - pi0_m) <= 1e-8 * pi0_max || Math.Abs(slope) < 1e-8 || bst_dual_obj > 1e-5 && (range / pi0_max < 1e-8 || (__ub - bst_dual_obj) / bst_dual_obj < 0.01 || bst_dual_obj / Math.Abs(slope) > 5e-7) || range / pi0_max < 1e-10)
                        break;
                    pi0_m = new_pi0;
                    iteration++;
                }
            }
            else
            {
                List<LineSegment> positive_segments = new List<LineSegment>
                {
                    new LineSegment(0, __inf)
                };
                List<LineSegment> negative_segments = new List<LineSegment>
                {
                    new LineSegment(pi0_max, -__inf)
                };
                double lb = 0;
                int iteration = 0;
                while (true)
                {
                    double ov = -f(pi0_m);
                    if (ov > lb)
                    {
                        lb = ov;
                        bst_pi0 = pi0_m;
                    }

                    var dual_sol = dsols.Last();
                    var new_ls = new LineSegment(ov, fye);
                    for (int k = 0; k < instance.K; k++)
                    {
                        new_ls.slope += dual_sol[k].Pi0SP;
                    }

                    new_ls.intercept -= new_ls.slope * pi0_m;
                    if (new_ls.slope >= 0)
                        positive_segments.Add(new_ls);
                    else
                        negative_segments.Add(new_ls);
                    LineSegment n = null;
                    double max_n = double.MinValue;
                    foreach (var ls in negative_segments)
                    {
                        if (ls.slope > max_n)
                        {
                            max_n = ls.slope;
                            n = ls;
                        }
                    }

                    LineSegment p = null;
                    double min_p = double.MaxValue;
                    foreach (var ls in positive_segments)
                    {
                        if (ls.slope < min_p)
                        {
                            min_p = ls.slope;
                            p = ls;
                        }
                    }

                    double new_pi0;
                    double ub;
                    if (p.slope == __inf)
                    {
                        new_pi0 = 0;
                        ub = n.intercept + new_pi0 * n.slope;
                    }
                    else if (n.slope == -__inf)
                    {
                        new_pi0 = pi0_max;
                        ub = p.intercept + new_pi0 * p.slope;
                    }
                    else
                    {
                        new_pi0 = -(p.intercept - n.intercept) / (p.slope - n.slope);
                        ub = Math.Max(n.intercept + new_pi0 * n.slope, p.intercept + new_pi0 * p.slope);
                    }

                    double gap = ub - lb;
                    if (lb > 0)
                        gap /= lb;
                    iteration++;
                    if (Math.Abs(new_pi0 - pi0_m) <= 1e-8 * pi0_max)
                        break;
                    if (lb > 0 && gap < 0.5)
                        break;
                    if (new_pi0 >= (1 - 1e-8) * pi0_max)
                    {
                        pi0_m = pi0_max;
                    }
                    else if (new_pi0 <= 1e-8 * pi0_max)
                    {
                        pi0_m = 1e-8 * pi0_max;
                    }
                    else
                        pi0_m = new_pi0;
                    if (iteration > 20)
                    {
                        break;
                    }
                }
            }

            bd_obj = bst_dual_obj;
            bpi0 = bst_pi0;
            for (int k = 0; k < instance.K; k++)
            {
                bd_sol[k].ObjValue = bd_obj;
            }

            Console.WriteLine(string.Join(" ", obj_vals));
            return bd_sol;
        }

        public static List<Generic.Benders.CInf>[] SeparateRP(Generic.Instance instance, Generic.Benders.SP[] sps, double[] sole, double[] soly, out double bd_obj, out double bpi0)
        {
            bd_obj = 0;
            bpi0 = 1;
            var cis = new List<Generic.Benders.CInf>[instance.K];
            int k = 0;
            if (sps[k].CT != CT.C || instance.K > 1)
            {
                throw new System.ArgumentException();
            }

            double[] ty = soly;
            double te = sole[k];
            if (instance.Blocks[k].f != null)
                te += ty.Prod(instance.Blocks[k].f);
            double[] dy = new double[instance.BV.Length];
            double dyn = 0;
            foreach (int j in instance.BV)
            {
                dy[j] = instance.CY[j] - ty[j];
                dyn += Math.Abs(dy[j]);
            }

            List<Generic.Benders.CInf> produced_cuts = new List<Generic.Benders.CInf>();
            List<double> obj_vals = new List<double>();
            List<double> alphas = new List<double>();
            for (int ai = 20; ai >= 0; ai -= 2)
            {
                double alpha = ai / 100.0;
                double[] y_alpha = new double[instance.BV.Length];
                foreach (int j in instance.BV)
                    y_alpha[j] = ty[j] + alpha * dy[j];
                double st_obj;
                double st_time;
                bool st_rd;
                Generic.Benders.CInf cut_info = sps[k].SeparateSP(y_alpha, true, true, out st_obj, out st_time, out st_rd);
                cut_info.IncludeF(1, instance.Blocks[k].f);
                produced_cuts.Add(cut_info);
                double obj_alpha = alpha * dyn - te + st_obj;
                if (instance.Blocks[k].f != null)
                    obj_alpha += y_alpha.Prod(instance.Blocks[k].f);
                obj_vals.Add(obj_alpha);
                alphas.Add(alpha);
                if (alpha == 0)
                    Console.Write("");
            }

            cis[k] = new List<Generic.Benders.CInf>();
            for (int i = 0; i < produced_cuts.Count; i++)
            {
                var ci = produced_cuts[i];
                ci.RemoveF(1, instance.Blocks[k].f);
                cis[k].Add(ci);
            }

            return cis;
        }

        public static List<Generic.Benders.CInf>[] SeparatePS(Generic.Instance instance, Generic.Benders.SP[] sps, double[] sole, double[] soly, List<int> Ks, bool pass_feas, bool tsvi1, bool tsvi2, bool tskp, bool f_norm, double th, out double[] yp, out double obj_val, out double bpi0)
        {
            if (Ks == null)
                Ks = Enumerable.Range(0, instance.K).ToList();
            int _K = Ks.Count;
            List<Generic.Benders.CInf>[] cis = new List<Generic.Benders.CInf>[_K];
            bool feas_first = false;
            obj_val = 0;
            bpi0 = 0;
            var yc = soly.ToArray();
            double[][] yps = new double[_K][];
            double[] zs = new double[_K];
            for (int _k = 0; _k < _K; _k++)
            {
                int k = Ks[_k];
                double e = sole[k];
                if (instance.Blocks[k].f != null)
                    e += yc.Prod(instance.Blocks[k].f);
                if (tskp && instance.Blocks[k].KPInfo != null)
                {
                    var kp_sol = sps[k].SeparateKP(k, yc, e, th, f_norm, feas_first, false, tsvi1, tsvi2, out yps[_k]);
                    if (kp_sol != null)
                    {
                        zs[_k] = kp_sol.ObjValue;
                        if (kp_sol.Pi0 > bpi0)
                            bpi0 = kp_sol.Pi0;
                        if (cis == null)
                            cis = new List<Generic.Benders.CInf>[_K];
                        var ci = kp_sol.ToCInf(instance.Blocks[k].KPInfo, instance.Blocks[k].f, true, false);
                        cis[_k] = new List<Generic.Benders.CInf>
                        {
                            ci
                        };
                        if (kp_sol.Pi0 == 0 && pass_feas)
                            break;
                    }
                }
                else if (instance.Blocks[k].SliceInfo != null)
                {
                    var tp_sol = sps[k].SeparateTPh(k, yc, e, th, false, tsvi1, tsvi2);
                    if (tp_sol != null)
                    {
                        zs[_k] = tp_sol.ObjValue;
                        if (tp_sol.Pi0 > bpi0)
                            bpi0 = tp_sol.Pi0;
                        if (cis == null)
                            cis = new List<Generic.Benders.CInf>[_K];
                        var ci = tp_sol.ToCInf(instance.Blocks[k].SliceInfo, instance.Blocks[k].f, true, false);
                        cis[_k] = new List<Generic.Benders.CInf>
                        {
                            ci
                        };
                        if (tp_sol.Pi0 == 0 && pass_feas)
                            break;
                    }
                }
                else
                {
                    var sub_sol = sps[k].Separate(yc, e, -1, true, out yps[_k]);
                    if (sub_sol != null)
                    {
                        zs[_k] = sub_sol.ObjValue;
                        if (sub_sol.Pi0 > bpi0)
                            bpi0 = sub_sol.Pi0;
                        if (cis == null)
                            cis = new List<Generic.Benders.CInf>[_K];
                        var ci = sub_sol.ToCInf(instance, k, false);
                        cis[_k] = new List<Generic.Benders.CInf>
                        {
                            ci
                        };
                        if (sub_sol.Pi0 == 0 && pass_feas)
                            break;
                    }
                }
            }

            yp = null;
            if (yps != null && yps.Any(_ => _ != null))
            {
                yp = new double[instance.BV.Length];
                double prbs = 0;
                for (int _k = 0; _k < _K; _k++)
                {
                    if (yps[_k] == null)
                        continue;
                    int k = Ks[_k];
                    prbs += instance.Blocks[k].P;
                    foreach (int j in instance.BV)
                        yp[j] += yps[_k][j] * instance.Blocks[k].P;
                    obj_val += zs[_k] * instance.Blocks[k].P;
                }

                if (prbs > 0)
                {
                    yp = yp.Times(1 / prbs);
                    obj_val /= prbs;
                }
                else
                    yp = null;
            }

            return cis;
        }

        public static List<Generic.Benders.CInf>[] SeparatePLS(Generic.Instance instance, Generic.Benders.SP[] sps, double[] sole, double[] soly, bool by, int ssize, bool pass_feas, double th, bool resol, bool verbose, out double z, out double[] yp)
        {
            if (ssize <= 0 || ssize >= instance.K)
                return SeparatePLS(instance, sps, sole, soly, null, 0, by, th, resol, verbose, out z, out yp);
            else
            {
                List<Generic.Benders.CInf>[] cis = new List<Generic.Benders.CInf>[instance.K];
                double iniz = 0;
                int start_k = 0;
                while (true)
                {
                    int _K = Math.Min(instance.K - start_k, ssize);
                    List<int> Ks = Enumerable.Range(start_k, _K).ToList();
                    var sub_cis = SeparatePLS(instance, sps, sole, soly, Ks, iniz, by, th, resol, verbose, out z, out yp);
                    iniz = z;
                    bool infeasibile_k = false;
                    for (int _k = 0; _k < _K; _k++)
                    {
                        cis[Ks[_k]] = sub_cis[_k];
                        if (sub_cis[_k] != null && sub_cis[_k].Count > 0 && sub_cis[_k].Last().E == 0)
                            infeasibile_k = true;
                    }

                    if (infeasibile_k && pass_feas)
                        break;
                    start_k += ssize;
                    if (start_k >= instance.K)
                        break;
                }

                return cis;
            }
        }

        public static List<Generic.Benders.CInf>[] SeparatePLS(Generic.Instance instance, Generic.Benders.SP[] sps, double[] sole, double[] soly, List<int> Ks, double iniz, bool by, double th, bool resol, bool verbose, out double z, out double[] yp)
        {
            var ct = sps[0].CT;
            if (!ct.Projective())
                throw new System.ArgumentException();
            int maxc = -1;
            if (Ks == null)
                Ks = Enumerable.Range(0, instance.K).ToList();
            int _K = Ks.Count;
            int n = instance.BV.Length;
            double[] ewfy = Ks.Select(l => sole[l]).ToArray();
            double[] efy = ewfy.ToArray();
            if (instance.f != null)
                for (int _l = 0; _l < _K; _l++)
                    efy[_l] = ewfy[_l] + soly.Prod(instance.Blocks[Ks[_l]].f);
            double[] yd = null, ed = null;
            if (ct == CT.CW || ct == CT.HCW)
            {
                if (instance.CY == null)
                    throw new InvalidOperationException("CW cut requires instance.CY to be set (non-null).");
                yd = instance.BV.Select(j => instance.CY[j] - soly[j]).ToArray();
                ed = new double[_K];
                for (int _l = 0; _l < _K; _l++)
                    ed[_l] = sps[Ks[_l]].Intq * 1.1 - ewfy[_l];
            }
            else if (ct == CT.MW || ct == CT.HMW)
            {
                if (instance.CY == null)
                    throw new InvalidOperationException("MW cut requires instance.CY to be set (non-null).");
                yd = instance.CY.ToArray();
                ed = Ks.Select(l => sps[l].Intq * 1.1).ToArray();
            }
            else
            {
                yd = new double[n];
                ed = Ks.Select(_ => 1.0).ToArray();
            }

            List<Generic.Benders.CInf>[] pcs = new List<Generic.Benders.CInf>[_K];
            double[] st_obj = new double[_K], st_time = new double[_K];
            int calls = 0;
            z = ct.Lp() ? 0 : iniz;
            bool feasible_z = false;
            int _k = 0;
            int loop_start = _k;
            double[] UB = Ks.Select(l => double.MaxValue).ToArray();
            double last_z = double.MinValue;
            int ni = 0;
            int iteration = 0;
            Func<double, double[]> get_yp = (_z) =>
            {
                double[] _yp = soly.ToArray();
                if (_z > 0)
                {
                    for (int j = 0; j < n; j++)
                    {
                        _yp[j] += _z * yd[j];
                        if (by && _yp[j] > 1)
                            _yp[j] = 1;
                    }
                }

                return _yp;
            };
            yp = get_yp(z);
            while (true)
            {
                iteration++;
                if (_k == loop_start)
                {
                    if (feasible_z)
                        break;
                    if (Math.Abs(z - last_z) <= th)
                        ni++;
                    else
                        ni = 0;
                    if (ni >= _K)
                    {
                        break;
                    }

                    feasible_z = true;
                    last_z = z;
                }

                bool feasible_zk = false;
                if (UB[_k] <= z)
                {
                    feasible_zk = true;
                }
                else
                {
                    var ci = sps[Ks[_k]].SeparateP(Ks[_k], yp, (ct == CT.MW || ct == CT.HMW) ? 1 + z : double.NaN, true, true, th, resol, out st_obj[_k], out st_time[_k], out bool st_red);
                    if (!st_red)
                        calls++;
                    if (st_obj[_k] * (1 - 1e-3) <= z * ed[_k] + ewfy[_k])
                    {
                        if (UB[_k] > z)
                            UB[_k] = z;
                        feasible_zk = true;
                    }

                    double lb_k = ci.RHS - ci.LHS(soly, ewfy[_k]);
                    if (lb_k > th)
                    {
                        double cut_norm;
                        double[] tau_pi0 = null;
                        if (ct.Lp())
                        {
                            tau_pi0 = new double[n + 1];
                            double pi0 = ci.E > 0 ? 1 : 0;
                            tau_pi0[n] = pi0;
                            for (int j = 0; j < n; j++)
                                tau_pi0[j] = ci.Y[j] - pi0 * instance.Blocks[Ks[_k]].f[j];
                            if (ct == CT.L1)
                                cut_norm = tau_pi0.Sum(_ => Math.Abs(_));
                            else if (ct == CT.LI)
                                cut_norm = tau_pi0.Max(_ => Math.Abs(_));
                            else
                                cut_norm = Math.Sqrt(tau_pi0.Sum(_ => _ * _));
                        }
                        else
                        {
                            cut_norm = ci.Y.Prod(yd) + ed[_k] * ci.E;
                            if (ct == CT.MW || ct == CT.HMW)
                                cut_norm -= ci.RHS;
                        }

                        lb_k /= cut_norm;
                        if (lb_k < UB[_k])
                        {
                            if (pcs[_k] == null)
                                pcs[_k] = new List<Generic.Benders.CInf>
                                {
                                    ci
                                };
                            else if (ci.NE(pcs[_k].Last(), false))
                                pcs[_k].Add(ci);
                        }

                        lb_k += th;
                        if (lb_k > z)
                        {
                            z = lb_k;
                            if (ct == CT.L1)
                            {
                                ed[_k] = Math.Sign(tau_pi0[n]);
                                for (int j = 0; j < n; j++)
                                    yd[j] = Math.Sign(tau_pi0[j]);
                            }
                            else if (ct == CT.LI)
                            {
                                yd = new double[n];
                                double d_sum = n;
                                for (int j = 0; j < n; j++)
                                {
                                    if (tau_pi0[j] >= cut_norm - th)
                                        yd[j] = 1;
                                    else if (tau_pi0[j] <= -cut_norm + th)
                                        yd[j] = -1;
                                    else
                                        d_sum--;
                                }

                                if (tau_pi0[n] >= cut_norm - th)
                                {
                                    ed[_k] = 1;
                                    d_sum++;
                                }

                                if (d_sum > 1)
                                {
                                    yd = yd.Times(1 / d_sum);
                                    ed[_k] /= d_sum;
                                }
                            }
                            else if (ct == CT.Lp)
                            {
                                ed[_k] = tau_pi0[n] / cut_norm;
                                for (int j = 0; j < n; j++)
                                    yd[j] = tau_pi0[j] / cut_norm;
                            }

                            yp = get_yp(z);
                        }
                    }
                }

                _k++;
                if (_k > _K - 1)
                    _k = 0;
                if (!feasible_zk)
                {
                    feasible_z = false;
                    loop_start = _k;
                }

                if (maxc > 0 && calls >= maxc)
                    break;
            }

            return pcs;
        }

        public static List<IRange> CreateCuts(Generic.Benders.SSol[] bd_sol, double bd_obj, double[] y, double[] e, double th, Generic.Instance instance, Master master, ST st)
        {
            List<IRange> cuts = new List<IRange>();
            if (st == ST.Multi)
            {
                for (int k = 0; k < instance.K; k++)
                {
                    if (bd_sol[k] == null)
                        continue;
                    if (bd_sol[k].ObjValue > th)
                    {
                        var ci = bd_sol[k].ToCInf(instance, k);
                        if (ci.LHS(y, e[k]) < ci.RHS - th)
                        {
                            IRange cut = ci.ToCut(master.cplex, master.y, master.e[k]);
                            cuts.Add(cut);
                        }
                    }
                }
            }
            else if (st == ST.Single)
            {
                if (bd_obj > th)
                {
                    Generic.Benders.CInf[] cis = new Generic.Benders.CInf[instance.K];
                    for (int k = 0; k < instance.K; k++)
                    {
                        if (bd_sol[k] != null)
                            cis[k] = bd_sol[k].ToCInf(instance, k);
                    }

                    List<IRange> agg_cuts = Generic.Benders.CInf.AggregateCuts(cis, master.cplex, master.y, master.e);
                    if (agg_cuts.Count > 0)
                        cuts.AddRange(agg_cuts);
                }
            }

            return cuts;
        }
    }
}
