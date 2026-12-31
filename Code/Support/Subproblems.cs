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
    public class KP
    {
        public class Info
        {
            /// <summary>
            /// min sum_{j} cj xj + f_j y_j
            /// st  sum_{j} A0j xj >= b
            ///             Aj xj  <  =  bj  y_j  ///x >=0, y in Y
            /// </summary>
            public int NRows0
            {
                get
                {
                    return b0 == null ? 0 : b0.Length;
                }
            }

            public string SName { get; set; }
            public double[] b0 { get; set; }
            public Slice[] Slices { get; set; }

            public static Info FromCFLP(FL.Instance flp)
            {
                int n = flp.J.Length, m = flp.I.Length;
                var kpi = new KP.Info
                {
                    b0 = Enumerable.Repeat(1.0, m).ToArray(),
                    SName = "CFLP",
                    Slices = new Slice[n]
                };
                for (int j = 0; j < n; j++)
                {
                    Slice s = new Slice(flp.C[j], flp.D.ToArray(), flp.S[j], m);
                    for (int i = 0; i < m; i++)
                        s.A0.Add(i, i, 1);
                    kpi.Slices[j] = s;
                }

                return kpi;
            }

            public static Info FromNDP(int nc, List<ND.Arc> arcs, List<ND.Commodity> cm, double[] d, double[][] c)
            {
                int n = arcs.Count, m = cm.Count;
                int rows0 = nc * m;
                double[] b0 = new double[rows0];
                for (int i = 0; i < m; i++)
                {
                    b0[i * nc + cm[i].From] = 1;
                    b0[i * nc + cm[i].To] = -1;
                }

                var kpi = new KP.Info
                {
                    b0 = b0,
                    SName = "CNDP",
                    Slices = new Slice[n]
                };
                for (int j = 0; j < n; j++)
                {
                    Slice s = new Slice(c[j], d, arcs[j].C, rows0);
                    for (int i = 0; i < m; i++)
                    {
                        s.A0.Add(i * nc + arcs[j].From, i, 1);
                        s.A0.Add(i * nc + arcs[j].To, i, -1);
                    }

                    kpi.Slices[j] = s;
                }

                return kpi;
            }

            public void UpdateObj(double scale)
            {
                foreach (Slice slice in Slices)
                    slice.UpdateObj(scale);
            }
        }

        public class Slice
        {
            public double[] C { get; set; }

            private double[] Co;
            private double cscale;
            public Mat A0 { get; set; }

            public int NVars
            {
                get
                {
                    return D.Length;
                }
            }

            public double[] D { get; set; }
            public double Cap { get; set; }

            public Slice(double[] C, double[] D, double cap, int row0)
            {
                this.C = C;
                this.D = D;
                this.Cap = cap;
                A0 = new Mat(row0, NVars);
            }

            public void UpdateObj(double scale)
            {
                if (cscale == 0)
                    Co = C.ToArray();
                cscale = scale;
                C = Co.Times(1 / scale);
            }
        }

        public class Solution
        {
            public double[] Pi { get; set; }
            public double[] Pj_c { get; set; }
            public double[][] Pj_vi { get; set; }
            public double Pi0 { get; set; }
            public double[] Tau { get; set; }
            public double ObjValue { get; set; }
            public double YObjValue { get; set; }
            public double TimeI { get; set; }
            public double TimeII { get; set; }

            public double Time
            {
                get
                {
                    return TimeI + TimeII;
                }
            }

            public void ToCInf(Info instance, double[] f, out double rhs, out double[] y, out double e, bool MIS = false, bool include_f = false)
            {
                int n = f.Length;
                rhs = 0;
                for (int i = 0; i < instance.NRows0; i++)
                    rhs += Pi[i] * instance.b0[i];
                e = MIS ? (Pi0 > 0 ? 1 : 0) : Pi0;
                //if (Tau == null)
                {
                    Tau = new double[n];
                    for (int j = 0; j < n; j++)
                    {
                        double t = -Pi0 * f[j];
                        t += Pj_c[j] * instance.Slices[j].Cap;
                        if (Pj_vi != null && Pj_vi[j] != null)
                            t += Pj_vi[j].Sum();
                        Tau[j] = t;
                    }
                }

                y = Tau.ToArray();
                if (!include_f)
                    for (int j = 0; j < n; j++)
                        y[j] += f[j] * Pi0;
                if (Pi0 > 0)
                {
                    e = 1;
                    rhs /= Pi0;
                    for (int j = 0; j < n; j++)
                        y[j] /= Pi0;
                }
                else
                {
                }
            }

            public Generic.Benders.CInf ToCInf(Info instance, double[] f, bool MIS = false, bool include_f = false)
            {
                ToCInf(instance, f, out double rhs, out double[] y, out double e, MIS, include_f);
                return new Generic.Benders.CInf(e, y, rhs, include_f);
            }
        }

        public class PhID : IDisposable
        {
            INumVar[] pi;
            string pi_s = "pi.";
            INumVar[] pj_c;
            string pj_cs = "pj_c.";
            INumVar[][] pj_vi;
            string pj_vis = "pj_vi.";
            INumVar pi0;
            string pi0_s = "p0";
            INumVar[] tau;
            IObjective objective;
            Cplx cpx;
            Info kp_info;
            double[] f, cy, iy;
            CT ct;
            bool comp_inf, tau_based, tsr0, ivi, f_norm, pi00;
            double mis_w0;
            int norm_p;
            string cJ1s;
            List<int> cJ1;
            double ce, pi0_obj_coef, iq, iqf;
            bool[] pi_used;
            IRange linrm;
            IRange[] tau_a, tau_yp, tau_yn;
            public PhID(Generic.Block block, CT ct, int norm_p, bool f_norm, bool comp_inf, bool ivi, bool tau_based, bool pi00, bool tsr0, double mis_w0, double iq, double[] iy)
            {
                if (cpx == null)
                {
                    cpx = new Cplx(true);
                    if (ct == CT.Lp)
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.RootAlgorithm, ILOG.CPLEX.Cplex.Algorithm.Barrier);
                    else if (ct == CT.C || ct == CT.HC)
                    {
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.RootAlgorithm, ILOG.CPLEX.Cplex.Algorithm.Primal);
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.Preprocessing.Presolve, false);
                    }
                }

                this.ct = ct;
                this.comp_inf = comp_inf;
                this.norm_p = norm_p;
                this.tsr0 = tsr0;
                this.tau_based = tau_based;
                this.ivi = ivi;
                this.mis_w0 = mis_w0;
                kp_info = block.KPInfo;
                f = block.f;
                this.f_norm = f_norm;
                this.pi00 = pi00;
                this.iq = iq;
                this.iy = iy;
                this.iqf = iy == null ? -1 : f == null ? iq : iq + iy.Prod(f);
                cy = null;
                cJ1s = "";
                cJ1 = null;
                ce = double.NaN;
            }

            public bool Setup(double[] y, double e, List<int> J1)
            {
                pi_used = new bool[kp_info.NRows0];
                int n1 = J1.Count;
                int n = y.Length;
                pi = cpx.NumVarArray(kp_info.NRows0, 0, double.MaxValue, Enumerable.Range(0, kp_info.NRows0).Select(i => pi_s + i).ToArray());
                pj_c = cpx.NumVarArray(n1, 0, double.MaxValue, Enumerable.Range(0, n1).Select(j => string.Format("{0}{1}", pj_cs, j)).ToArray());
                pj_vi = new INumVar[n1][];
                for (int _j = 0; _j < n1; _j++)
                {
                    int j = J1[_j];
                    var sl = kp_info.Slices[j];
                    if (ivi)
                        pj_vi[_j] = cpx.NumVarArray(sl.NVars, 0, double.MaxValue, Enumerable.Range(0, sl.NVars).Select(i => string.Format("{0}{1}.{2}", pj_vis, j, i)).ToArray());
                }

                pi0 = null;
                if (!pi00 && ct != CT.C)
                {
                    pi0 = cpx.NumVar(0, (comp_inf && ct.Lp(true)) || ct == CT.LI ? 1 : double.MaxValue);
                    pi0.Name = pi0_s;
                }

                for (int _j = 0; _j < n1; _j++)
                {
                    int j = J1[_j];
                    var sl = kp_info.Slices[j];
                    for (int l = 0; l < sl.NVars; l++)
                    {
                        ILinearNumExpr cnt = cpx.LinearNumExpr();
                        var col = sl.A0.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cnt.AddTerm(pi[i], v);
                            pi_used[i] = true;
                        }

                        cnt.AddTerm(pj_c[_j], -sl.D[l]);
                        if (ivi)
                            cnt.AddTerm(pj_vi[_j][l], -1);
                        if (pi0 == null)
                            cpx.AddLe(cnt, pi00 ? 0 : sl.C[l]);
                        else
                            cpx.AddLe(cnt, cpx.Prod(pi0, sl.C[l]));
                    }
                }

                tau = null;
                if (tau_based || ct == CT.Lp)
                {
                    tau = cpx.NumVarArray(n1, double.MinValue, double.MaxValue, J1.Select(j => "t." + j).ToArray());
                    tau_a = new IRange[n1];
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        ILinearNumExpr tau_expr = cpx.LinearNumExpr();
                        tau_expr.AddTerm(pj_c[_j], kp_info.Slices[j].Cap);
                        if (ivi)
                        {
                            for (int i = 0; i < kp_info.Slices[j].NVars; i++)
                                tau_expr.AddTerm(pj_vi[_j][i], 1);
                        }

                        if (!pi00 && f_norm)
                        {
                            if (pi0 == null)
                                tau_expr.Constant += -f[j];
                            else
                                tau_expr.AddTerm(-f[j], pi0);
                        }

                        tau_expr.AddTerm(-1, tau[_j]);
                        tau_a[_j] = cpx.AddEq(tau_expr, 0);
                    }
                }

                if (ct != CT.C)
                {
                    if (ct == CT.Lp)
                    {
                        var nrm2 = cpx.QuadNumExpr();
                        if (norm_p == 2)
                        {
                            for (int _j = 0; _j < n1; _j++)
                                nrm2.AddTerm(1, tau[_j], tau[_j]);
                            if (!pi00 && !comp_inf)
                                nrm2.AddTerm(1, pi0, pi0);
                        }
                        else if (norm_p == 4)
                        {
                            var tau_L2 = cpx.NumVarArray(n1, 0, double.MaxValue);
                            for (int _j = 0; _j < n1; _j++)
                            {
                                cpx.AddGe(tau_L2[_j], cpx.Prod(tau[_j], tau[_j]));
                                nrm2.AddTerm(1, tau_L2[_j], tau_L2[_j]);
                            }

                            if (!pi00 && !comp_inf)
                            {
                                var tau0_L2 = cpx.NumVar(0, double.MaxValue);
                                cpx.AddGe(tau0_L2, cpx.Prod(1, pi0, pi0));
                                nrm2.AddTerm(1, tau0_L2, tau0_L2);
                            }
                        }

                        cpx.AddLe(nrm2, 1);
                    }
                    else if (ct == CT.L1 || ct == CT.L1R)
                    {
                        ILinearNumExpr nrm = cpx.LinearNumExpr();
                        if (pi00 || !f_norm || ct == CT.L1R)
                        {
                            if (tau != null)
                            {
                                for (int _j = 0; _j < n; _j++)
                                    nrm.AddTerm(1, tau[_j]);
                            }
                            else
                            {
                                double pi0_coef = 0;
                                if (!comp_inf)
                                    pi0_coef = 1;
                                if (f_norm)
                                    pi0_coef += J1.Sum(j => f[j]);
                                for (int _j = 0; _j < n1; _j++)
                                {
                                    int j = J1[_j];
                                    nrm.AddTerm(pj_c[_j], kp_info.Slices[j].Cap);
                                    if (ivi)
                                    {
                                        for (int i = 0; i < kp_info.Slices[j].NVars; i++)
                                            nrm.AddTerm(pj_vi[_j][i], 1);
                                    }
                                }

                                if (!pi00)
                                    nrm.AddTerm(pi0_coef, pi0);
                            }
                        }
                        else if (ct == CT.L1)
                        {
                            if (!comp_inf)
                                nrm.AddTerm(1, pi0);
                            var tau_L1 = cpx.NumVarArray(n1, 0, double.MaxValue, J1.Select(j => "tl." + j).ToArray());
                            for (int _j = 0; _j < n1; _j++)
                                nrm.AddTerm(1, tau_L1[_j]);
                            if (tau_based)
                            {
                                for (int _j = 0; _j < n1; _j++)
                                {
                                    cpx.AddLe(tau[_j], tau_L1[_j]);
                                    cpx.AddGe(tau[_j], cpx.Prod(-1, tau_L1[_j]));
                                }
                            }
                            else
                            {
                                tau_yp = new IRange[n];
                                tau_yn = new IRange[n];
                                for (int _j = 0; _j < n1; _j++)
                                {
                                    int j = J1[_j];
                                    foreach (double s in new[]
                                    {
                                        -1,
                                        1
                                    }

                                    )
                                    {
                                        ILinearNumExpr nrmj = cpx.LinearNumExpr();
                                        if (!pi00)
                                            nrmj.AddTerm(-f[j] * s, pi0);
                                        nrmj.AddTerm(pj_c[_j], kp_info.Slices[j].Cap * s);
                                        if (ivi)
                                        {
                                            for (int i = 0; i < kp_info.Slices[j].NVars; i++)
                                                nrmj.AddTerm(pj_vi[_j][i], s);
                                        }

                                        nrmj.AddTerm(-1, tau_L1[_j]);
                                        if (s == 1)
                                            tau_yp[_j] = cpx.AddLe(nrmj, 0);
                                        else
                                            tau_yn[_j] = cpx.AddLe(nrmj, 0);
                                    }
                                }
                            }
                        }

                        cpx.AddEq(nrm, 1);
                    }
                    else if (ct == CT.LI)
                    {
                        if (tau_based)
                        {
                            for (int _j = 0; _j < n1; _j++)
                            {
                                if (!pi00 && f_norm)
                                    tau[_j].LB = -1;
                                tau[_j].UB = 1;
                            }
                        }
                        else
                        {
                            tau_yp = new IRange[n1];
                            if (!pi00 && f_norm)
                                tau_yn = new IRange[n1];
                            for (int _j = 0; _j < n1; _j++)
                            {
                                int j = J1[_j];
                                foreach (double s in new[]
                                {
                                    -1,
                                    1
                                }

                                )
                                {
                                    if ((pi00 || !f_norm) && s == -1)
                                        continue;
                                    ILinearNumExpr nrmj = cpx.LinearNumExpr();
                                    nrmj.AddTerm(pj_c[_j], kp_info.Slices[j].Cap * s);
                                    if (ivi)
                                        for (int i = 0; i < kp_info.Slices[j].NVars; i++)
                                            nrmj.AddTerm(pj_vi[_j][i], s);
                                    if (!pi00 && f_norm)
                                        nrmj.AddTerm(-f[j] * s, pi0);
                                    if (s == 1)
                                        tau_yp[_j] = cpx.AddLe(nrmj, 1);
                                    else
                                        tau_yn[_j] = cpx.AddLe(nrmj, 1);
                                }
                            }
                        }
                    }
                    else
                    {
                        if (ct == CT.MIS)
                        {
                            ILinearNumExpr nrm = cpx.LinearNumExpr();
                            double pi0_coef = mis_w0;
                            double[] pj_coefs_c = new double[n1];
                            double[][] pj_coefs_vi = new double[n1][];
                            // H-历史诱导割 (HMIS / HC) 通过 HCutContext 注入偏离系数
                            bool isHMIS = HCutContext.IsActive && HCutContext.ActiveCT == CT.HMIS;
                            bool isHC = HCutContext.IsActive && HCutContext.ActiveCT == CT.HC;
                            for (int _j = 0; _j < n1; _j++)
                            {
                                int j = J1[_j];
                                if (isHMIS)
                                    pj_coefs_c[_j] = HCutContext.GetMultiplier(j + 1);
                                else if (isHC)
                                    pj_coefs_c[_j] = HCutContext.GetAdditive(j + 1);
                                else
                                    pj_coefs_c[_j] = 1;
                                if (ivi)
                                {
                                    double vi_coef = isHC ? HCutContext.GetAdditive(j + 1) : (isHMIS ? HCutContext.GetMultiplier(j + 1) : 1.0);
                                    pj_coefs_vi[_j] = Enumerable.Repeat(vi_coef, kp_info.Slices[j].NVars).ToArray();
                                }
                            }

                            double pi0_w = isHMIS ? HCutContext.GetMultiplier(0) : 1.0;
                            if (!pi00)
                                nrm.AddTerm(pi0, pi0_w);
                            for (int _j = 0; _j < n1; _j++)
                            {
                                nrm.AddTerm(pj_c[_j], pj_coefs_c[_j] / pi0_coef);
                                if (pj_coefs_vi[_j] != null)
                                    nrm.AddTerms(pj_vi[_j], pj_coefs_vi[_j].Times(1 / pi0_coef));
                            }

                            linrm = cpx.AddEq(nrm, 1);
                        }
                        else if (ct == CT.MW)
                        {
                            ILinearNumExpr nrm = cpx.LinearNumExpr();
                            double pi0_coef = iq * (1 + 1e-2);
                            // HMW 乘性偏离: 在 (Bȳ-b) 与 μ 上施加 (1+α·(φ-1))
                            bool isHMW = HCutContext.IsActive && HCutContext.ActiveCT == CT.HMW;
                            double[] b0_scaled = kp_info.b0.Times(-1);
                            if (isHMW)
                                for (int i = 0; i < b0_scaled.Length; i++)
                                    b0_scaled[i] = HCutContext.ApplySigned(b0_scaled[i], i + 1);
                            if (tau != null)
                            {
                                if (f_norm)
                                    pi0_coef = iqf * (1 + 1e-2);
                                nrm.AddTerms(pi, b0_scaled);
                                for (int _j = 0; _j < n1; _j++)
                                {
                                    int j = J1[_j];
                                    double iy_coef = iy[j];
                                    if (isHMW)
                                        iy_coef = HCutContext.ApplySigned(iy_coef, j + 1);
                                    nrm.AddTerm(iy_coef, tau[_j]);
                                }
                            }
                            else
                            {
                                nrm.AddTerms(pi, b0_scaled);
                                for (int _j = 0; _j < n1; _j++)
                                {
                                    int j = J1[_j];
                                    var sl = kp_info.Slices[j];
                                    double pj_coef = sl.Cap * iy[j];
                                    double vi_coef = iy[j];
                                    if (isHMW)
                                    {
                                        pj_coef = HCutContext.ApplySigned(pj_coef, j + 1);
                                        vi_coef = HCutContext.ApplySigned(vi_coef, j + 1);
                                    }

                                    nrm.AddTerm(pj_coef, pj_c[_j]);
                                    for (int l = 0; l < sl.NVars; l++)
                                        nrm.AddTerm(vi_coef, pj_vi[_j][l]);
                                }
                            }

                            if (!pi00)
                            {
                                double pi0_w = isHMW ? pi0_coef * HCutContext.GetMultiplier(0) : pi0_coef;
                                nrm.AddTerm(pi0, pi0_w);
                            }

                            linrm = cpx.AddLe(nrm, 1);
                        }
                        else if (ct == CT.CW)
                        {
                        //will update when separating the point
                        }
                        else
                        {
                            throw new ArgumentException("Not supported");
                        }
                    }
                }

                ILinearNumExpr obj = cpx.LinearNumExpr();
                for (int i = 0; i < kp_info.NRows0; i++)
                {
                    if (kp_info.b0[i] != 0)
                    {
                        if (!pi_used[i] && kp_info.b0[i] > 0)
                            return false;
                        obj.AddTerm(pi[i], kp_info.b0[i]);
                        pi_used[i] = true;
                    }
                }

                if (tsr0)
                    cpx.AddLe(cpx.ScalProd(pi, kp_info.b0), 1);
                pi0_obj_coef = e;
                if (tau == null || !f_norm)
                    pi0_obj_coef -= J1.Sum(j => f[j] * y[j]);
                if (tau != null)
                {
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        if (y[j] >= 1e-6)
                            obj.AddTerm(-y[j], tau[_j]);
                    }
                }
                else
                {
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        if (y[j] < 1e-6)
                            continue;
                        var sl = kp_info.Slices[j];
                        obj.AddTerm(-sl.Cap * y[j], pj_c[_j]);
                        if (ivi)
                        {
                            for (int i = 0; i < sl.NVars; i++)
                            {
                                obj.AddTerm(-y[j], pj_vi[_j][i]);
                            }
                        }
                    }
                }

                if (pi0 != null)
                    obj.AddTerm(-pi0_obj_coef, pi0);
                objective = cpx.AddMaximize(obj);
                cy = y.ToArray();
                cJ1 = J1.ToList();
                ce = e;
                cJ1s = string.Join(",", J1);
                return true;
            }

            private void RefreshHistoryNormalization(List<int> J1)
            {
                if (linrm == null || !HCutContext.IsActive)
                    return;
                int n1 = J1.Count;
                if (ct == CT.MIS && (HCutContext.ActiveCT == CT.HMIS || HCutContext.ActiveCT == CT.HC))
                {
                    double pi0_coef = mis_w0;
                    bool isHMIS = HCutContext.ActiveCT == CT.HMIS;
                    bool isHC = HCutContext.ActiveCT == CT.HC;
                    if (!pi00)
                    {
                        double pi0_w = isHMIS ? HCutContext.GetMultiplier(0) : 1.0;
                        cpx.SetLinearCoef(linrm, pi0, pi0_w);
                    }

                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        double coef = isHC ? HCutContext.GetAdditive(j + 1) : HCutContext.GetMultiplier(j + 1);
                        cpx.SetLinearCoef(linrm, pj_c[_j], coef / pi0_coef);
                        if (ivi && pj_vi[_j] != null)
                        {
                            double viCoef = coef / pi0_coef;
                            cpx.SetLinearCoefs(linrm, pj_vi[_j], Enumerable.Repeat(viCoef, kp_info.Slices[j].NVars).ToArray());
                        }
                    }

                    return;
                }

                if (ct == CT.MW && HCutContext.ActiveCT == CT.HMW)
                {
                    double pi0_coef = iq * (1 + 1e-2);
                    double[] b0_scaled = kp_info.b0.Times(-1);
                    for (int i = 0; i < b0_scaled.Length; i++)
                        b0_scaled[i] = HCutContext.ApplySigned(b0_scaled[i], i + 1);
                    cpx.SetLinearCoefs(linrm, pi, b0_scaled);
                    if (tau != null)
                    {
                        if (f_norm)
                            pi0_coef = iqf * (1 + 1e-2);
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            double iy_coef = HCutContext.ApplySigned(iy[j], j + 1);
                            cpx.SetLinearCoef(linrm, tau[_j], iy_coef);
                        }
                    }
                    else
                    {
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            var sl = kp_info.Slices[j];
                            double pj_coef = HCutContext.ApplySigned(sl.Cap * iy[j], j + 1);
                            double vi_coef = HCutContext.ApplySigned(iy[j], j + 1);
                            cpx.SetLinearCoef(linrm, pj_c[_j], pj_coef);
                            if (ivi && pj_vi[_j] != null)
                                cpx.SetLinearCoefs(linrm, pj_vi[_j], Enumerable.Repeat(vi_coef, sl.NVars).ToArray());
                        }
                    }

                    if (!pi00)
                        cpx.SetLinearCoef(linrm, pi0, pi0_coef * HCutContext.GetMultiplier(0));
                }
            }

            public Solution Solve(double[] y, double e, List<int> J1, double th, out double[] yp)
            {
                yp = null;
                var J1s = string.Join(",", J1);
                bool just_setup = false;
                if (cJ1 == null || J1.Count != cJ1.Count || cJ1s != J1s)
                {
                    just_setup = Setup(y, e, J1);
                    if (!just_setup)
                        return null;
                }

                int n1 = J1.Count;
                int n = y.Length;
                if (!just_setup)
                {
                    if (!pi00 && Math.Abs(e - ce) > th)
                    {
                        pi0_obj_coef = e;
                        if (tau == null || !f_norm)
                            pi0_obj_coef -= J1.Sum(j => f[j] * y[j]);
                        if (ct != CT.C)
                            cpx.SetLinearCoef(objective, pi0, -pi0_obj_coef);
                        ce = e;
                    }

                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        if (Math.Abs(y[j] - cy[j]) > th)
                        {
                            if (tau != null)
                                cpx.SetLinearCoef(objective, tau[_j], -y[j]);
                            else
                            {
                                cpx.SetLinearCoef(objective, -kp_info.Slices[j].Cap * y[j], pj_c[_j]);
                                if (ivi)
                                    for (int i = 0; i < kp_info.Slices[j].NVars; i++)
                                        cpx.SetLinearCoef(objective, -y[j], pj_vi[_j][i]);
                            }

                            cy[j] = y[j];
                        }
                    }
                }

                RefreshHistoryNormalization(J1);
                if (ct == CT.CW)
                {
                    if (iqf == -1 || !tau_based)
                        throw new NotImplementedException();
                    double pi0_coef = iqf * (1 + 1e-1) - e;
                    double[] tau_coefs = new double[n];
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        tau_coefs[j] = iy[j] - y[j];
                    }

                    // HCW 乘性偏离: 在 B(ȳ-ŷ) 与 (η̄-η̂-fᵀ(ȳ-ŷ)) 上施加 (1+α·(φ-1))
                    bool isHCW = HCutContext.IsActive && HCutContext.ActiveCT == CT.HCW;
                    if (isHCW)
                    {
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            tau_coefs[j] = HCutContext.ApplySigned(tau_coefs[j], j + 1);
                        }

                        pi0_coef *= HCutContext.GetMultiplier(0);
                    }

                    double scale = 1;
                    if (linrm == null)
                    {
                        ILinearNumExpr nrm = cpx.LinearNumExpr();
                        if (!pi00)
                            nrm.AddTerm(pi0, pi0_coef / scale);
                        nrm.AddTerms(tau, tau_coefs.Times(1 / scale));
                        linrm = cpx.AddLe(nrm, 1);
                    }
                    else
                    {
                        if (!pi00)
                            cpx.SetLinearCoef(linrm, pi0, pi0_coef / scale);
                        cpx.SetLinearCoefs(linrm, tau, tau_coefs.Times(1 / scale));
                    }
                }

                double start = cpx.GetTime();
                bool solved = cpx.Solve();
                Solution solution = new Solution
                {
                    Pi = new double[pi.Length],
                    Pj_c = new double[n],
                    TimeI = cpx.GetTime() - start
                };
                if (!solved)
                {
                    return null;
                }

                if (cpx.GetCplexStatus() == Cplex.CplexStatus.Unbounded)
                {
                    if (ct == CT.C)
                    {
                        var ray = cpx.GetRay();
                        var it = ray.GetLinearEnumerator();
                        while (it.MoveNext())
                        {
                            var nv = it.NumVar;
                            var v = it.Value;
                            if (nv.Name.StartsWith(pi_s))
                            {
                                int pi_ind = int.Parse(nv.Name.Substring(pi_s.Length));
                                solution.Pi[pi_ind] = v;
                            }
                            else if (nv.Name.StartsWith(pj_cs))
                            {
                                int j = int.Parse(nv.Name.Substring(pj_cs.Length));
                                solution.Pj_c[j] = v;
                            }
                            else if (nv.Name.StartsWith(pj_vis))
                            {
                                var pj_ind = nv.Name.Substring(pj_vis.Length).Split('.').Select(_ => int.Parse(_)).ToArray();
                                int j = pj_ind[0];
                                if (solution.Pj_vi == null)
                                    solution.Pj_vi = new double[n][];
                                if (solution.Pj_vi[j] == null)
                                    solution.Pj_vi[j] = new double[kp_info.Slices[j].NVars];
                                solution.Pj_vi[j][pj_ind[1]] = v;
                            }
                            else
                            {
                                Console.WriteLine("Whatt??");
                                Console.WriteLine(nv.Name);
                            }
                        }

                        solution.Pi0 = 0;
                        solution.ObjValue = double.MaxValue;
                    }
                    else
                        return null;
                }
                else
                {
                    solution.ObjValue = cpx.ObjValue;
                    if (ct == CT.C)
                    {
                        solution.Pi0 = pi00 ? 0 : 1;
                        solution.YObjValue = solution.ObjValue;
                        solution.ObjValue -= solution.Pi0 * pi0_obj_coef;
                    }
                    else
                    {
                        solution.Pi0 = pi00 ? 0 : cpx.GetValue(pi0);
                        solution.YObjValue = solution.ObjValue - solution.Pi0 * pi0_obj_coef;
                    }

                    for (int i = 0; i < kp_info.NRows0; i++)
                    {
                        if (pi_used[i])
                            solution.Pi[i] = cpx.GetValue(pi[i]);
                    }

                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        solution.Pj_c[j] = cpx.GetValue(pj_c[_j]);
                    }

                    if (ivi)
                    {
                        solution.Pj_vi = new double[n][];
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            solution.Pj_vi[j] = cpx.GetValues(pj_vi[_j]);
                        }
                    }

                    if (tau != null)
                    {
                        solution.Tau = new double[n];
                        yp = y.ToArray();
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            solution.Tau[j] = cpx.GetValue(tau[_j]);
                            if (!f_norm)
                                solution.Tau[j] -= solution.Pi0 * f[j];
                            yp[j] = cpx.GetDual(tau_a[_j]);
                        }
                    }
                    else if (tau_yp != null)
                    {
                        yp = y.ToArray();
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            yp[j] += cpx.GetDual(tau_yp[_j]);
                            if (tau_yn != null)
                                yp[j] -= cpx.GetDual(tau_yn[_j]);
                        }
                    }
                    else if (ct == CT.CW || ct == CT.HCW)
                    {
                        yp = y.ToArray();
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            yp[j] += solution.ObjValue * (iy[j] - y[j]);
                        }
                    }
                    else if (ct == CT.MW || ct == CT.HMW)
                    {
                        yp = y.ToArray();
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            yp[j] += solution.ObjValue * iy[j];
                        }
                    }
                    else if (ct == CT.L1R)
                    {
                        yp = y.ToArray();
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            yp[j] += solution.ObjValue;
                        }
                    }
                    else if (ct != CT.C)
                    {
                        if (ct.Projective())
                        {
                            throw new System.Exception("What??");
                        }

                        yp = null;
                    }
                }

                bool check_solution = false;
                if (check_solution)
                {
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        var sl = kp_info.Slices[j];
                        double[] rhss = new double[sl.NVars];
                        double[] lhss = new double[sl.NVars];
                        for (int l = 0; l < sl.NVars; l++)
                        {
                            double rhs = -solution.Pi0 * sl.C[l];
                            var col = sl.A0.Columns[l];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                rhs += col.Values[_i] * solution.Pi[i];
                            }

                            rhss[l] = rhs;
                            double lhs = 0;
                            lhs += solution.Pj_c[j] * sl.D[l];
                            if (ivi && solution.Pj_vi != null && solution.Pj_vi[j] != null)
                                for (int i = 0; i < sl.NVars; i++)
                                    lhs += solution.Pj_vi[j][i];
                            lhss[l] = lhs;
                            if (lhs < rhs - 1e-10)
                                Console.WriteLine("What??");
                        }
                    }
                }

                return solution;
            }

            ~PhID()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }

            public void Dispose()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }
        }

        public static void SeparatePhII(List<int> J0, Solution sol, Generic.Block block, bool ivi)
        {
            var kp_info = block.KPInfo;
            var f = block.f;
            int n = f.Length;
            if (sol.Pj_c == null)
                sol.Pj_c = new double[n];
            if (ivi && sol.Pj_vi == null)
                sol.Pj_vi = new double[n][];
            if (sol.Tau == null)
                sol.Tau = new double[n];
            Action<int> solve_j = (j) =>
            {
                var sl = kp_info.Slices[j];
                double[] ratios = new double[sl.NVars];
                List<int> items = new List<int>();
                for (int l = 0; l < sl.NVars; l++)
                {
                    double rhs = -sol.Pi0 * sl.C[l];
                    var col = sl.A0.Columns[l];
                    for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                    {
                        int i = col.NonZeroEntries[_i];
                        rhs += col.Values[_i] * sol.Pi[i];
                    }

                    if (sl.D[l] > 0)
                    {
                        double r = rhs / sl.D[l];
                        if (r > 0)
                            items.Add(l);
                        ratios[l] = r;
                    }
                }

                double ratio = Generic.Benders.SP.SolveKPD(sl.D, ratios, items, sl.Cap);
                sol.Pj_c[j] = ratio;
                sol.Pj_vi[j] = new double[sl.NVars];
                foreach (var i in items)
                {
                    if (ratios[i] > ratio)
                        sol.Pj_vi[j][i] = (ratios[i] - ratio) * sl.D[i];
                }

                sol.Tau[j] = sol.Pj_c[j] * sl.Cap + items.Sum(i => sol.Pj_vi[j][i]) - sol.Pi0 * f[j];
            };
            var start = System.DateTime.Now;
            Parallel.ForEach(J0, solve_j);
            sol.TimeII += (DateTime.Now - start).TotalSeconds;
        }

        public class PhIPC : IDisposable
        {
            Cplx cplex;
            INumVar[][] x;
            INumVar[] q;
            IRange[] _r, _s;
            IObjective objective;
            bool yb;
            KP.Info kp_inf;
            public double[] ly;
            int tcnt;
            public PhIPC(KP.Info kp_inf, bool yb)
            {
                this.kp_inf = kp_inf;
                this.yb = yb;
                if (cplex == null)
                    cplex = new Cplx();
                else
                    cplex.ClearModel();
                cplex.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Dual);
                cplex.SetParam(Cplex.Param.Preprocessing.Presolve, false);
                int n = kp_inf.Slices.Length;
                this.ly = new double[n];
                x = new INumVar[n][];
                for (int j = 0; j < n; j++)
                    x[j] = cplex.NumVarArray(kp_inf.Slices[j].NVars, 0, yb ? ly[j] : double.MaxValue);
                if (!yb)
                    q = cplex.NumVarArray(n, double.MinValue, double.MaxValue);
                ILinearNumExpr obj = cplex.LinearNumExpr();
                for (int j = 0; j < n; j++)
                    obj.AddTerms(kp_inf.Slices[j].C, x[j]);
                objective = cplex.AddMinimize(obj);
                tcnt = 0;
                _r = new IRange[kp_inf.NRows0];
                for (int i = 0; i < kp_inf.NRows0; i++)
                {
                    ILinearNumExpr ct = cplex.LinearNumExpr();
                    for (int j = 0; j < n; j++)
                    {
                        var row = kp_inf.Slices[j].A0.Rows[i];
                        if (row == null)
                            continue;
                        for (int _l = 0; _l < row.NonZeroEntries.Count; _l++)
                        {
                            int l = row.NonZeroEntries[_l];
                            double v = row.Values[_l];
                            ct.AddTerm(v, x[j][l]);
                        }
                    }

                    _r[i] = cplex.AddGe(ct, kp_inf.b0[i]);
                    tcnt++;
                }

                _s = new IRange[n];
                for (int j = 0; j < n; j++)
                {
                    var sl = kp_inf.Slices[j];
                    var sup_j = cplex.LinearNumExpr();
                    sup_j.AddTerms(sl.D, x[j]);
                    if (!yb)
                    {
                        sup_j.AddTerm(-sl.Cap, q[j]);
                        _s[j] = cplex.AddLe(sup_j, 0);
                        tcnt++;
                    }
                    else
                    {
                        _s[j] = cplex.AddLe(sup_j, ly[j] * sl.Cap);
                        tcnt++;
                    }
                }

                if (!yb)
                    for (int j = 0; j < n; j++)
                        for (int i = 0; i < kp_inf.Slices[j].NVars; i++)
                        {
                            cplex.AddLe(x[j][i], q[j]);
                            tcnt++;
                        }
            }

            public void Reset()
            {
                for (int j = 0; j < x.Length; j++)
                    cplex.SetLinearCoefs(objective, kp_inf.Slices[j].C, x[j]);
            }

            public Solution Separate(double[] y, double b_m, out double[] rc, bool compute_pjc)
            {
                int n = y.Length;
                if (yb)
                {
                    for (int j = 0; j < n; j++)
                    {
                        if (ly[j] != y[j])
                        {
                            _s[j].UB = y[j] * kp_inf.Slices[j].Cap;
                            for (int l = 0; l < kp_inf.Slices[j].NVars; l++)
                            {
                                x[j][l].UB = y[j];
                            }

                            ly[j] = y[j];
                        }
                    }
                }
                else
                {
                    for (int j = 0; j < n; j++)
                    {
                        if (ly[j] != y[j])
                        {
                            q[j].LB = q[j].UB = y[j];
                            ly[j] = y[j];
                        }
                    }
                }

                if (!double.IsNaN(b_m))
                {
                    for (int i = 0; i < _r.Length; i++)
                    {
                        _r[i].LB = kp_inf.b0[i] * b_m;
                    }
                }

                Solution sol = new Solution();
                double start = cplex.GetTime();
                bool solved = cplex.Solve();
                sol.TimeI = cplex.GetTime() - start;
                if (solved)
                {
                    sol.Pi0 = 1;
                    sol.Pi = cplex.GetDuals(_r);
                    sol.YObjValue = cplex.ObjValue;
                    if (!yb)
                        rc = cplex.GetReducedCosts(q);
                    else
                    {
                        rc = null;
                        if (compute_pjc)
                        {
                            sol.Pj_c = cplex.GetDuals(_s);
                        }
                    }
                }
                else
                {
                    rc = null;
                    if (cplex.GetCplexStatus() == Cplex.CplexStatus.Infeasible)
                    {
                        sol.Pi0 = 0;
                        sol.YObjValue = double.MaxValue;
                        double[] pi_farkas = new double[tcnt];
                        IConstraint[] ct_farkas = new IConstraint[tcnt];
                        double fr = cplex.DualFarkas(ct_farkas, pi_farkas);
                        sol.Pi = new double[kp_inf.NRows0];
                        for (int i = 0; i < kp_inf.NRows0; i++)
                            sol.Pi[i] = pi_farkas[i];
                        if (compute_pjc)
                        {
                            sol.Pj_c = new double[n];
                            for (int j = 0; j < n; j++)
                                sol.Pj_c[j] = pi_farkas[kp_inf.NRows0 + j];
                        }
                    }
                    else
                        return null;
                }

                return sol;
            }

            ~PhIPC()
            {
                if (cplex != null)
                    cplex.Clear();
            }

            public void Dispose()
            {
                if (cplex != null)
                    cplex.Clear();
            }
        }
    }

    public class PSep : IDisposable
    {
        Cplx cplex;
        public Cplex.Status LastStatus { get; private set; }
        public Cplex.CplexStatus LastDetailedStatus { get; private set; }

        INumVar[] x;
        INumVar[] q;
        public List<int> yc_ind;
        List<int> bc_ind;
        IRange[] constraints;
        IObjective objective;
        bool yb;
        Generic.Block block_info;
        public double[] ly;
        public PSep(Generic.Instance instance, int k, bool yb, double[] y, double timeLimit = 0)
        {
            this.block_info = instance.Blocks[k];
            this.yb = yb;
            if (cplex == null)
                cplex = new Cplx();
            else
                cplex.ClearModel();
            cplex.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Dual);
            cplex.SetParam(Cplex.Param.Preprocessing.Presolve, false);
            if (timeLimit > 0)
                cplex.SetParam(Cplex.Param.TimeLimit, timeLimit);
            int n = instance.BV.Length;
            this.ly = new double[n];
            x = cplex.NumVarArray(instance.CV.Length, 0, double.MaxValue, instance.CV.Select(l => "x" + l).ToArray());
            if (!yb)
                q = cplex.NumVarArray(n, y, y, instance.BV.Select(j => "q" + j).ToArray());
            ILinearNumExpr obj = cplex.LinearNumExpr();
            foreach (int l in instance.CV)
            {
                if (block_info.c[l] != 0)
                    obj.AddTerm(block_info.c[l], x[l]);
            }

            objective = cplex.AddMinimize(obj);
            constraints = new IRange[instance.CR.Length];
            yc_ind = new List<int>();
            bc_ind = new List<int>();
            foreach (int i in instance.CR)
            {
                ILinearNumExpr ct = cplex.LinearNumExpr();
                double rhs = block_info.b[i];
                var row = block_info.A.Rows[i];
                if (row != null)
                {
                    for (int _l = 0; _l < row.NonZeroEntries.Count; _l++)
                    {
                        int l = row.NonZeroEntries[_l];
                        double v = row.Values[_l];
                        ct.AddTerm(v, x[l]);
                    }
                }

                row = block_info.B.Rows[i];
                bool contains_y = false;
                if (row != null)
                {
                    for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                    {
                        int j = row.NonZeroEntries[_j];
                        double v = row.Values[_j];
                        if (yb)
                        {
                            if (v != 0)
                            {
                                contains_y = true;
                                rhs -= v * y[j];
                            }
                        }
                        else
                        {
                            ct.AddTerm(v, q[j]);
                        }
                    }
                }

                constraints[i] = cplex.AddGe(ct, rhs);
                if (contains_y)
                {
                    yc_ind.Add(i);
                }
                else if (block_info.b[i] != 0)
                {
                    bc_ind.Add(i);
                }
            }

            ly = y.ToArray();
        }

        public void Reset()
        {
            for (int l = 0; l < x.Length; l++)
                if (block_info.c[l] != 0)
                    cplex.SetLinearCoef(objective, block_info.c[l], x[l]);
        }

        public Generic.Benders.SSol Separate(double[] y, double bm, out double[] rc, bool compute_pjc)
        {
            int n = y.Length;
            if (yb)
            {
                foreach (int i in yc_ind)
                {
                    double rhs = block_info.b[i];
                    if (!double.IsNaN(bm))
                        rhs *= bm;
                    var row = block_info.B.Rows[i];
                    for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                    {
                        int j = row.NonZeroEntries[_j];
                        double v = row.Values[_j];
                        rhs -= v * y[j];
                    }

                    var ct = constraints[i];
                    constraints[i].LB = rhs;
                }

                ly = y.ToArray();
            }
            else
            {
                for (int j = 0; j < n; j++)
                {
                    if (ly[j] != y[j])
                    {
                        q[j].LB = q[j].UB = y[j];
                        ly[j] = y[j];
                    }
                }
            }

            // Restore the original RHS after a scaled MW line-search solve.
            foreach (int i in bc_ind)
                constraints[i].LB = block_info.b[i] * (double.IsNaN(bm) ? 1.0 : bm);
            Generic.Benders.SSol solution = new Generic.Benders.SSol();
            double start = cplex.GetTime();
            bool solved = cplex.Solve();
            LastStatus = cplex.GetStatus();
            LastDetailedStatus = cplex.GetCplexStatus();
            solution.Time = cplex.GetTime() - start;
            rc = null;
            if (solved)
            {
                solution.Pi0 = 1;
                solution.Pi = cplex.GetDuals(constraints);
                solution.YObjValue = cplex.ObjValue;
                if (!yb)
                    rc = cplex.GetReducedCosts(q);
            }
            else
            {
                if (cplex.GetCplexStatus() == Cplex.CplexStatus.Infeasible)
                {
                    solution.Pi0 = 0;
                    solution.YObjValue = double.MaxValue;
                    int total_constraints = constraints.Length;
                    double[] pi_farkas = new double[total_constraints];
                    IConstraint[] ct_farkas = new IConstraint[total_constraints];
                    double fr = cplex.DualFarkas(ct_farkas, pi_farkas);
                    solution.Pi = pi_farkas;
                }
                else
                    return null;
            }

            return solution;
        }

        ~PSep()
        {
            Dispose();
        }

        public void Dispose()
        {
            if (cplex != null)
            {
                cplex.Clear();
                cplex = null;
            }

            GC.SuppressFinalize(this);
        }
    }

    public class Sliced
    {
        public class Info
        {
            /// <summary>
            /// min sum_{j} cj xj + f_j y_j
            /// st  sum_{j} A0j xj >= b
            ///             Aj xj  <  =  bj  y_j  ///x >=0, y in Y
            /// </summary>
            public int NRows0
            {
                get
                {
                    return b0 == null ? 0 : b0.Length;
                }
            }

            public string SName { get; set; }
            public double[] b0 { get; set; }
            public Slice[] Slices { get; set; }

            public static Info FromCFLP(FL.Instance flp)
            {
                int n = flp.J.Length, m = flp.I.Length;
                var bdi = new Sliced.Info
                {
                    b0 = Enumerable.Repeat(1.0, m).ToArray(),
                    SName = "CFLP",
                    Slices = new Slice[n]
                };
                int block_rows = 1;
                int block_rows_vi = 0;
                block_rows_vi = m;
                for (int j = 0; j < n; j++)
                {
                    Slice s = new Slice(m, block_rows, block_rows_vi, m);
                    s.C = flp.C[j];
                    int row = 0;
                    s.b_[row] = flp.S[j];
                    for (int i = 0; i < m; i++)
                        s.A_.Add(row, i, flp.D[i]);
                    row = 0;
                    for (int i = 0; i < m; i++)
                    {
                        s.A_vi.Add(row, i, 1);
                        s.b_vi[row] = 1;
                        row++;
                    }

                    for (int i = 0; i < m; i++)
                        s.A0.Add(i, i, 1);
                    bdi.Slices[j] = s;
                }

                return bdi;
            }

            public static Info FromNDP(int nc, List<ND.Arc> arcs, List<ND.Commodity> cm, double[] d, double[][] C, int ci, bool cap, bool av)
            {
                if (!cap)
                {
                    cm = new List<ND.Commodity>
                    {
                        cm[ci]
                    };
                    d = new double[]
                    {
                        d[ci]
                    };
                    C = C.Select(c => new[] { c[ci] }).ToArray();
                }

                int n = arcs.Count, m = cm.Count;
                int rows0 = nc * m;
                double[] b0 = new double[rows0];
                for (int i = 0; i < m; i++)
                {
                    b0[i * nc + cm[i].From] = 1;
                    b0[i * nc + cm[i].To] = -1;
                }

                var bdi = new Sliced.Info
                {
                    b0 = b0,
                    SName = cap ? "CNDP" : "UNDP",
                    Slices = new Slice[n]
                };
                int sr = 0;
                int srv = 0;
                if (cap)
                {
                    sr = 1;
                    if (av)
                        srv = m;
                }
                else
                {
                    sr = m;
                }

                for (int j = 0; j < n; j++)
                {
                    Slice s = new Slice(m, sr, srv, rows0);
                    s.C = C[j];
                    int row = 0;
                    if (cap)
                    {
                        s.b_[row] = arcs[j].C;
                        for (int i = 0; i < m; i++)
                            s.A_.Add(row, i, d[i]);
                    }

                    if (av || !cap)
                    {
                        var A = cap ? s.A_vi : s.A_;
                        var b = cap ? s.b_vi : s.b_;
                        row = 0;
                        for (int i = 0; i < m; i++)
                        {
                            A.Add(row, i, 1);
                            b[row] = 1;
                            row++;
                        }
                    }

                    for (int i = 0; i < m; i++)
                    {
                        s.A0.Add(i * nc + arcs[j].From, i, 1);
                        s.A0.Add(i * nc + arcs[j].To, i, -1);
                    }

                    bdi.Slices[j] = s;
                }

                return bdi;
            }

            public void UpdateObj(double scale)
            {
                foreach (Slice slice in Slices)
                    slice.UpdateObj(scale);
            }
        }

        public class Slice
        {
            public double[] C { get; set; }

            private double[] Co;
            private double cscale;
            public Mat A0 { get; set; }
            public int NVars { get; set; }
            public Mat A_ { get; set; }
            public double[] b_ { get; set; }
            public int NRows_ { get; set; }
            public Mat A_vi { get; set; }
            public double[] b_vi { get; set; }
            public int NRows_vi { get; set; }

            public Slice(int c_var_count, int row_count, int row_count_vi, int row_count0)
            {
                C = new double[c_var_count];
                NVars = c_var_count;
                b_ = new double[row_count];
                A_ = new Mat(row_count, c_var_count);
                NRows_ = row_count;
                NRows_vi = row_count_vi;
                if (row_count_vi > 0)
                {
                    b_vi = new double[row_count_vi];
                    A_vi = new Mat(row_count_vi, c_var_count);
                }

                A0 = new Mat(row_count0, c_var_count);
            }

            public void UpdateObj(double scale)
            {
                if (cscale == 0)
                    Co = C.ToArray();
                cscale = scale;
                C = Co.Times(1 / scale);
            }
        }

        public class Solution
        {
            public double[] Pi { get; set; }
            public double[][] Pj_ { get; set; }
            public double[][] Pj_vi { get; set; }
            public double Pi0 { get; set; }
            public double[] Tau { get; set; }
            public double ObjValue { get; set; }
            public double YObjValue { get; set; }
            public double TimeI { get; set; }
            public double TimeII { get; set; }

            public double Time
            {
                get
                {
                    return TimeI + TimeII;
                }
            }

            public void ToCInf(Info instance, double[] f, out double rhs, out double[] y, out double e, bool MIS = false, bool include_f = false)
            {
                int n = f.Length;
                rhs = 0;
                for (int i = 0; i < instance.NRows0; i++)
                    rhs += Pi[i] * instance.b0[i];
                e = MIS ? (Pi0 > 0 ? 1 : 0) : Pi0;
                //if (Tau == null)
                {
                    Tau = new double[n];
                    for (int j = 0; j < n; j++)
                    {
                        double t = -Pi0 * f[j];
                        if (Pj_[j] != null)
                            for (int i = 0; i < instance.Slices[j].NRows_; i++)
                                t += Pj_[j][i] * instance.Slices[j].b_[i];
                        if (Pj_vi != null && Pj_vi[j] != null)
                            for (int i = 0; i < instance.Slices[j].NRows_vi; i++)
                                t += Pj_vi[j][i] * instance.Slices[j].b_vi[i];
                        Tau[j] = t;
                    }
                }

                y = Tau.ToArray();
                if (!include_f)
                    for (int j = 0; j < n; j++)
                        y[j] += f[j] * Pi0;
                if (Pi0 > 0)
                {
                    e = 1;
                    rhs /= Pi0;
                    for (int j = 0; j < n; j++)
                        y[j] /= Pi0;
                }
                else
                {
                }
            }

            public Generic.Benders.CInf ToCInf(Info instance, double[] f, bool MIS = false, bool include_f = false)
            {
                ToCInf(instance, f, out double rhs, out double[] y, out double e, MIS, include_f);
                return new Generic.Benders.CInf(e, y, rhs, include_f);
            }
        }

        public class PhIR : IDisposable
        {
            INumVar[] pi;
            string pi_s = "pi.";
            INumVar[][] pj_;
            string pj_prefix = "pj_.";
            INumVar[][] pj_vi;
            string pj_vis = "pj_vi.";
            INumVar pi0;
            string pi0_s = "p0";
            INumVar[] tau;
            IObjective objective;
            Cplx cpx;
            Info instance;
            double[] f;
            CT ct;
            bool comp_inf;
            bool tau_based;
            bool tsr0;
            bool ivi;
            double mis_w0;
            int norm_p;
            double[] cy;
            string cJ1s;
            List<int> cJ1;
            double ce;
            double pi0_obj_coef;
            bool[] pi_used;
            public PhIR(Generic.Block block, CT ct, int norm_p, bool comp_inf, bool ivi, bool tau_based, bool tsr0, double mis_w0)
            {
                if (cpx == null)
                {
                    cpx = new Cplx(true);
                    if (ct == CT.Lp)
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.RootAlgorithm, ILOG.CPLEX.Cplex.Algorithm.Barrier);
                    else if (ct == CT.C || ct == CT.HC)
                    {
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.RootAlgorithm, ILOG.CPLEX.Cplex.Algorithm.Primal);
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.Preprocessing.Presolve, false);
                    }
                }

                this.ct = ct;
                this.comp_inf = comp_inf;
                this.norm_p = norm_p;
                this.tsr0 = tsr0;
                this.tau_based = tau_based;
                this.ivi = ivi;
                this.mis_w0 = mis_w0;
                this.instance = block.SliceInfo;
                this.f = block.f;
                cy = null;
                cJ1s = "";
                cJ1 = null;
                ce = double.NaN;
            }

            public bool Setup(double[] y, double e, List<int> J1)
            {
                cpx.ClearModel();
                pi_used = new bool[instance.NRows0];
                int n1 = J1.Count;
                int n = y.Length;
                pi = cpx.NumVarArray(instance.NRows0, 0, double.MaxValue, Enumerable.Range(0, instance.NRows0).Select(i => pi_s + i).ToArray());
                pj_ = new INumVar[n1][];
                pj_vi = new INumVar[n1][];
                for (int _j = 0; _j < n1; _j++)
                {
                    int j = J1[_j];
                    var sl = instance.Slices[j];
                    pj_[_j] = cpx.NumVarArray(sl.NRows_, 0, double.MaxValue, Enumerable.Range(0, sl.NRows_).Select(i => string.Format("{0}{1}.{2}", pj_prefix, j, i)).ToArray());
                    if (ivi && sl.NRows_vi > 0)
                        pj_vi[_j] = cpx.NumVarArray(sl.NRows_vi, 0, double.MaxValue, Enumerable.Range(0, sl.NRows_vi).Select(i => string.Format("{0}{1}.{2}", pj_vis, j, i)).ToArray());
                }

                pi0 = null;
                if (ct != CT.C)
                {
                    pi0 = cpx.NumVar(0, (comp_inf && (ct == CT.L1 || ct == CT.Lp || ct == CT.L1R)) || ct == CT.LI ? 1 : double.MaxValue);
                    pi0.Name = pi0_s;
                }

                for (int _j = 0; _j < n1; _j++)
                {
                    int j = J1[_j];
                    var sl = instance.Slices[j];
                    for (int l = 0; l < sl.NVars; l++)
                    {
                        ILinearNumExpr cnt = cpx.LinearNumExpr();
                        var col = sl.A0.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cnt.AddTerm(pi[i], v);
                            pi_used[i] = true;
                        }

                        col = sl.A_.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cnt.AddTerm(pj_[_j][i], -v);
                        }

                        if (ivi && sl.NRows_vi > 0)
                        {
                            col = sl.A_vi.Columns[l];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                double v = col.Values[_i];
                                cnt.AddTerm(pj_vi[_j][i], -v);
                            }
                        }

                        if (ct == CT.C)
                            cpx.AddLe(cnt, sl.C[l]);
                        else
                            cpx.AddLe(cnt, cpx.Prod(pi0, sl.C[l]));
                    }
                }

                tau = null;
                if (tau_based || ct == CT.Lp)
                {
                    tau = cpx.NumVarArray(n1, double.MinValue, double.MaxValue, J1.Select(j => "t." + j).ToArray());
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        ILinearNumExpr tau_expr = cpx.LinearNumExpr();
                        for (int i = 0; i < instance.Slices[j].NRows_; i++)
                            tau_expr.AddTerm(pj_[_j][i], instance.Slices[j].b_[i]);
                        if (ivi && instance.Slices[j].NRows_vi > 0)
                        {
                            for (int i = 0; i < instance.Slices[j].NRows_vi; i++)
                                tau_expr.AddTerm(pj_vi[_j][i], instance.Slices[j].b_vi[i]);
                        }

                        if (pi0 == null)
                            tau_expr.Constant += -f[j];
                        else
                            tau_expr.AddTerm(-f[j], pi0);
                        cpx.AddEq(tau_expr, tau[_j]);
                    }
                }

                if (ct != CT.C)
                {
                    if (ct == CT.Lp)
                    {
                        var nrm2 = cpx.QuadNumExpr();
                        if (norm_p == 2)
                        {
                            for (int _j = 0; _j < n1; _j++)
                                nrm2.AddTerm(1, tau[_j], tau[_j]);
                            if (!comp_inf)
                                nrm2.AddTerm(1, pi0, pi0);
                        }
                        else if (norm_p == 4)
                        {
                            var tau_L2 = cpx.NumVarArray(n1, 0, double.MaxValue);
                            for (int _j = 0; _j < n1; _j++)
                            {
                                cpx.AddGe(tau_L2[_j], cpx.Prod(tau[_j], tau[_j]));
                                nrm2.AddTerm(1, tau_L2[_j], tau_L2[_j]);
                            }

                            if (!comp_inf)
                            {
                                var tau0_L2 = cpx.NumVar(0, double.MaxValue);
                                cpx.AddGe(tau0_L2, cpx.Prod(1, pi0, pi0));
                                nrm2.AddTerm(1, tau0_L2, tau0_L2);
                            }
                        }

                        cpx.AddLe(nrm2, 1);
                    }
                    else if (ct == CT.L1)
                    {
                        var tau_L1 = cpx.NumVarArray(n1, 0, double.MaxValue, J1.Select(j => "tl." + j).ToArray());
                        ILinearNumExpr nrm = cpx.LinearNumExpr();
                        if (!comp_inf)
                            nrm.AddTerm(1, pi0);
                        for (int _j = 0; _j < n1; _j++)
                            nrm.AddTerm(1, tau_L1[_j]);
                        cpx.AddEq(nrm, 1);
                        if (tau_based)
                        {
                            for (int _j = 0; _j < n1; _j++)
                            {
                                cpx.AddLe(tau[_j], tau_L1[_j]);
                                cpx.AddGe(tau[_j], cpx.Prod(-1, tau_L1[_j]));
                            }
                        }
                        else
                        {
                            for (int _j = 0; _j < n1; _j++)
                            {
                                int j = J1[_j];
                                ILinearNumExpr nrmj = cpx.LinearNumExpr();
                                nrmj.AddTerm(-f[j], pi0);
                                for (int i = 0; i < instance.Slices[j].NRows_; i++)
                                    nrmj.AddTerm(pj_[_j][i], instance.Slices[j].b_[i]);
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                {
                                    for (int i = 0; i < instance.Slices[j].NRows_vi; i++)
                                        nrmj.AddTerm(pj_vi[_j][i], instance.Slices[j].b_vi[i]);
                                }

                                cpx.AddLe(nrmj, tau_L1[_j]);
                                cpx.AddGe(nrmj, cpx.Prod(-1, tau_L1[_j]));
                            }
                        }
                    }
                    else if (ct == CT.LI)
                    {
                        if (tau_based)
                        {
                            for (int _j = 0; _j < n1; _j++)
                            {
                                tau[_j].LB = -1;
                                tau[_j].UB = 1;
                            }
                        }
                        else
                        {
                            for (int _j = 0; _j < n1; _j++)
                            {
                                int j = J1[_j];
                                ILinearNumExpr nrmj = cpx.LinearNumExpr();
                                nrmj.AddTerm(-f[j], pi0);
                                for (int i = 0; i < instance.Slices[j].NRows_; i++)
                                    nrmj.AddTerm(pj_[_j][i], instance.Slices[j].b_[i]);
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                {
                                    for (int i = 0; i < instance.Slices[j].NRows_vi; i++)
                                        nrmj.AddTerm(pj_vi[_j][i], instance.Slices[j].b_vi[i]);
                                }

                                cpx.AddLe(nrmj, 1);
                                cpx.AddGe(nrmj, -1);
                            }
                        }
                    }
                    else
                    {
                        double pi0_coef = 0;
                        double[][] pj_coefs_ = new double[n1][];
                        double[][] pj_coefs_vi = new double[n1][];
                        if (ct == CT.L1R)
                        {
                            pi0_coef = J1.Sum(j => f[j]);
                            if (!comp_inf)
                                pi0_coef += 1;
                            for (int _j = 0; _j < n1; _j++)
                            {
                                int j = J1[_j];
                                pj_coefs_[_j] = instance.Slices[j].b_.ToArray();
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                    pj_coefs_vi[_j] = instance.Slices[j].b_vi.ToArray();
                            }
                        }
                        else if (ct == CT.MIS)
                        {
                            pi0_coef = mis_w0;
                            for (int _j = 0; _j < n1; _j++)
                            {
                                int j = J1[_j];
                                pj_coefs_[_j] = Enumerable.Repeat(1.0, instance.Slices[j].NRows_).ToArray();
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                    pj_coefs_vi[_j] = Enumerable.Repeat(1.0, instance.Slices[j].NRows_vi).ToArray();
                            }
                        }
                        else
                        {
                            throw new ArgumentException("Not supported");
                        }

                        ILinearNumExpr nrm = cpx.LinearNumExpr();
                        if (ct == CT.L1R && comp_inf)
                        {
                            nrm.AddTerm(pi0, pi0_coef);
                            for (int _j = 0; _j < n1; _j++)
                            {
                                nrm.AddTerms(pj_[_j], pj_coefs_[_j]);
                                if (pj_coefs_vi[_j] != null)
                                    nrm.AddTerms(pj_vi[_j], pj_coefs_vi[_j]);
                            }
                        }
                        else
                        {
                            nrm.AddTerm(pi0, 1);
                            for (int _j = 0; _j < n1; _j++)
                            {
                                nrm.AddTerms(pj_[_j], pj_coefs_[_j].Times(1 / pi0_coef));
                                if (pj_coefs_vi[_j] != null)
                                    nrm.AddTerms(pj_vi[_j], pj_coefs_vi[_j].Times(1 / pi0_coef));
                            }
                        }

                        cpx.AddEq(nrm, 1);
                    }
                }

                ILinearNumExpr obj = cpx.LinearNumExpr();
                for (int i = 0; i < instance.NRows0; i++)
                {
                    if (instance.b0[i] != 0)
                    {
                        if (!pi_used[i] && instance.b0[i] > 0)
                            return false;
                        obj.AddTerm(pi[i], instance.b0[i]);
                        pi_used[i] = true;
                    }
                }

                if (tsr0)
                    cpx.AddLe(cpx.ScalProd(pi, instance.b0), 1);
                pi0_obj_coef = e;
                if (tau != null)
                {
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        if (y[j] >= 1e-6)
                            obj.AddTerm(-y[j], tau[_j]);
                    }
                }
                else
                {
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        if (y[j] < 1e-6)
                            continue;
                        pi0_obj_coef -= f[j] * y[j];
                        var b = instance.Slices[j].b_;
                        for (int i = 0; i < b.Length; i++)
                        {
                            if (b[i] != 0)
                                obj.AddTerm(-b[i] * y[j], pj_[_j][i]);
                        }

                        if (ivi && instance.Slices[j].NRows_vi > 0)
                        {
                            b = instance.Slices[j].b_vi;
                            for (int i = 0; i < b.Length; i++)
                            {
                                if (b[i] != 0)
                                    obj.AddTerm(-b[i] * y[j], pj_vi[_j][i]);
                            }
                        }
                    }
                }

                if (ct != CT.C)
                    obj.AddTerm(-pi0_obj_coef, pi0);
                objective = cpx.AddMaximize(obj);
                cy = y.ToArray();
                cJ1 = J1.ToList();
                ce = e;
                cJ1s = string.Join(",", J1);
                return true;
            }

            public Solution Solve(double[] y, double e, List<int> J1, double th)
            {
                var J1_str = string.Join(",", J1);
                bool just_setup = false;
                if (cJ1 == null || J1.Count != cJ1.Count || cJ1s != J1_str)
                {
                    just_setup = Setup(y, e, J1);
                    if (!just_setup)
                        return null;
                }

                int n1 = J1.Count;
                int n = y.Length;
                if (!just_setup)
                {
                    if (Math.Abs(e - ce) > th)
                    {
                        pi0_obj_coef = e;
                        if (tau == null)
                            for (int _j = 0; _j < n1; _j++)
                            {
                                int j = J1[_j];
                                pi0_obj_coef -= f[j] * y[j];
                            }

                        if (ct != CT.C)
                            cpx.SetLinearCoef(objective, pi0, -pi0_obj_coef);
                        ce = e;
                    }

                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        if (Math.Abs(y[j] - cy[j]) > th)
                        {
                            if (tau != null)
                                cpx.SetLinearCoef(objective, tau[_j], -y[j]);
                            else
                            {
                                cpx.SetLinearCoefs(objective, instance.Slices[j].b_.Times(-y[j]), pj_[_j]);
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                    cpx.SetLinearCoefs(objective, instance.Slices[j].b_vi.Times(-y[j]), pj_vi[_j]);
                            }

                            cy[j] = y[j];
                        }
                    }
                }

                double start = cpx.GetTime();
                bool solved = cpx.Solve();
                Solution solution = new Solution
                {
                    Pi = new double[pi.Length],
                    Pj_ = new double[n][],
                    TimeI = cpx.GetTime() - start
                };
                if (!solved)
                {
                    return null;
                }

                if (cpx.GetCplexStatus() == Cplex.CplexStatus.Unbounded)
                {
                    if (ct == CT.C)
                    {
                        var ray = cpx.GetRay();
                        var it = ray.GetLinearEnumerator();
                        while (it.MoveNext())
                        {
                            var nv = it.NumVar;
                            var v = it.Value;
                            if (nv.Name.StartsWith(pi_s))
                            {
                                int pi_ind = int.Parse(nv.Name.Substring(pi_s.Length));
                                solution.Pi[pi_ind] = v;
                            }
                            else if (nv.Name.StartsWith(pj_prefix))
                            {
                                var pj_ind = nv.Name.Substring(pj_prefix.Length).Split('.').Select(_ => int.Parse(_)).ToArray();
                                int j = pj_ind[0];
                                if (solution.Pj_[j] == null)
                                    solution.Pj_[j] = new double[instance.Slices[j].NRows_];
                                solution.Pj_[j][pj_ind[1]] = v;
                            }
                            else if (nv.Name.StartsWith(pj_vis))
                            {
                                var pj_ind = nv.Name.Substring(pj_vis.Length).Split('.').Select(_ => int.Parse(_)).ToArray();
                                int j = pj_ind[0];
                                if (solution.Pj_vi == null)
                                    solution.Pj_vi = new double[n][];
                                if (solution.Pj_vi[j] == null)
                                    solution.Pj_vi[j] = new double[instance.Slices[j].NRows_vi];
                                solution.Pj_vi[j][pj_ind[1]] = v;
                            }
                            else
                            {
                                Console.WriteLine("Whatt??");
                                Console.WriteLine(nv.Name);
                            }
                        }

                        solution.Pi0 = 0;
                        solution.ObjValue = double.MaxValue;
                    }
                    else
                        return null;
                }
                else
                {
                    solution.ObjValue = cpx.ObjValue;
                    if (ct == CT.C)
                    {
                        solution.Pi0 = 1;
                        solution.YObjValue = solution.ObjValue;
                        solution.ObjValue -= solution.Pi0 * pi0_obj_coef;
                    }
                    else
                    {
                        solution.Pi0 = cpx.GetValue(pi0);
                        solution.YObjValue = solution.ObjValue - solution.Pi0 * pi0_obj_coef;
                    }

                    for (int i = 0; i < instance.NRows0; i++)
                    {
                        if (pi_used[i])
                            solution.Pi[i] = cpx.GetValue(pi[i]);
                    }

                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        solution.Pj_[j] = cpx.GetValues(pj_[_j]);
                    }

                    if (ivi)
                    {
                        solution.Pj_vi = new double[n][];
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            if (instance.Slices[j].NRows_vi > 0)
                                solution.Pj_vi[j] = cpx.GetValues(pj_vi[_j]);
                        }
                    }

                    if (tau != null)
                    {
                        solution.Tau = new double[n];
                        for (int _j = 0; _j < n1; _j++)
                        {
                            int j = J1[_j];
                            solution.Tau[j] = cpx.GetValue(tau[_j]);
                        }
                    }
                }

                bool check_solution = false;
                if (check_solution)
                {
                    for (int _j = 0; _j < n1; _j++)
                    {
                        int j = J1[_j];
                        var sl = instance.Slices[j];
                        double[] rhss = new double[sl.NVars];
                        double[] lhss = new double[sl.NVars];
                        for (int l = 0; l < sl.NVars; l++)
                        {
                            double rhs = -solution.Pi0 * sl.C[l];
                            var col = sl.A0.Columns[l];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                rhs += col.Values[_i] * solution.Pi[i];
                            }

                            rhss[l] = rhs;
                            double lhs = 0;
                            if (solution.Pj_[j] != null)
                            {
                                col = sl.A_.Columns[l];
                                for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                                {
                                    int i = col.NonZeroEntries[_i];
                                    double v = col.Values[_i];
                                    lhs += solution.Pj_[j][i] * v;
                                }
                            }

                            if (ivi && sl.NRows_vi > 0)
                            {
                                if (solution.Pj_vi != null && solution.Pj_vi[j] != null)
                                {
                                    col = sl.A_vi.Columns[l];
                                    for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                                    {
                                        int i = col.NonZeroEntries[_i];
                                        double v = col.Values[_i];
                                        lhs += solution.Pj_vi[j][i] * v;
                                    }
                                }
                            }

                            lhss[l] = lhs;
                            if (lhs < rhs - 1e-10)
                                Console.WriteLine("What??");
                        }
                    }
                }

                return solution;
            }

            ~PhIR()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }

            public void Dispose()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }
        }

        public class Ph0 : IDisposable
        {
            INumVar[] pi;
            INumVar[][] pj_;
            INumVar[][] pj_vi;
            INumVar[] tau;
            IObjective objective;
            Cplx cpx;
            Info instance;
            CT ct;
            bool ivi;
            bool tau_based;
            bool tsr0;
            int norm_p;
            double[] cy;
            public Ph0(Info instance, CT ct, int norm_p, bool ivi, bool tau_based, bool tsr0)
            {
                if (ct == CT.C)
                    throw new System.ArgumentException();
                this.ct = ct;
                this.norm_p = norm_p;
                this.tsr0 = tsr0;
                this.tau_based = tau_based;
                this.ivi = ivi;
                this.instance = instance;
                cy = null;
            }

            public void Setup(double[] y)
            {
                if (cpx == null)
                {
                    cpx = new Cplx(true);
                    if (ct == CT.Lp)
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.RootAlgorithm, ILOG.CPLEX.Cplex.Algorithm.Barrier);
                }

                int n = y.Length;
                List<int> bin_vars = Enumerable.Range(0, n).ToList();
                cy = y.ToArray();
                pi = cpx.NumVarArray(instance.NRows0, 0, double.MaxValue, Enumerable.Range(0, instance.NRows0).Select(i => "pi." + i).ToArray());
                pj_ = new INumVar[n][];
                pj_vi = new INumVar[n][];
                for (int _j = 0; _j < n; _j++)
                {
                    int j = bin_vars[_j];
                    pj_[_j] = cpx.NumVarArray(instance.Slices[j].NRows_, 0, double.MaxValue, Enumerable.Range(0, instance.Slices[j].NRows_).Select(i => string.Format("pj_.{0}.{1}", j, i)).ToArray());
                    if (ivi && instance.Slices[j].NRows_vi > 0)
                        pj_vi[_j] = cpx.NumVarArray(instance.Slices[j].NRows_vi, 0, double.MaxValue, Enumerable.Range(0, instance.Slices[j].NRows_vi).Select(i => string.Format("pj_vi.{0}.{1}", j, i)).ToArray());
                }

                for (int _j = 0; _j < n; _j++)
                {
                    int j = bin_vars[_j];
                    var b = instance.Slices[j];
                    for (int l = 0; l < b.NVars; l++)
                    {
                        ILinearNumExpr cnt = cpx.LinearNumExpr();
                        var col = b.A0.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cnt.AddTerm(pi[i], v);
                        }

                        col = b.A_.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cnt.AddTerm(pj_[_j][i], -v);
                        }

                        if (ivi && instance.Slices[j].NRows_vi > 0)
                        {
                            col = b.A_vi.Columns[l];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                double v = col.Values[_i];
                                cnt.AddTerm(pj_vi[_j][i], -v);
                            }
                        }

                        cpx.AddLe(cnt, 0);
                    }
                }

                tau = null;
                if (ct == CT.Lp)
                {
                    tau = cpx.NumVarArray(n, double.MinValue, double.MaxValue, bin_vars.Select(j => "t." + j).ToArray());
                    for (int _j = 0; _j < n; _j++)
                    {
                        int j = bin_vars[_j];
                        ILinearNumExpr tau_expr = cpx.LinearNumExpr();
                        tau_expr.AddTerms(pj_[_j], instance.Slices[j].b_);
                        if (ivi && instance.Slices[j].NRows_vi > 0)
                            tau_expr.AddTerms(pj_vi[_j], instance.Slices[j].b_vi);
                        cpx.AddEq(tau_expr, tau[_j]);
                    }
                }

                if (ct != CT.C)
                {
                    if (ct == CT.Lp)
                    {
                        var nrm2 = cpx.QuadNumExpr();
                        if (norm_p == 2)
                        {
                            for (int _j = 0; _j < n; _j++)
                                nrm2.AddTerm(1, tau[_j], tau[_j]);
                        }
                        else if (norm_p == 4)
                        {
                            var tau_L2 = cpx.NumVarArray(n, 0, double.MaxValue);
                            for (int _j = 0; _j < n; _j++)
                            {
                                cpx.AddGe(tau_L2[_j], cpx.Prod(tau[_j], tau[_j]));
                                nrm2.AddTerm(1, tau_L2[_j], tau_L2[_j]);
                            }
                        }

                        cpx.AddLe(nrm2, 1);
                    }
                    else if (ct == CT.L1 || ct == CT.L1R)
                    {
                        ILinearNumExpr nrm = cpx.LinearNumExpr();
                        if (tau != null)
                        {
                            for (int _j = 0; _j < n; _j++)
                                nrm.AddTerm(1, tau[_j]);
                        }
                        else
                        {
                            for (int _j = 0; _j < n; _j++)
                            {
                                int j = bin_vars[_j];
                                nrm.AddTerms(pj_[_j], instance.Slices[j].b_);
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                    nrm.AddTerms(pj_vi[_j], instance.Slices[j].b_vi);
                            }
                        }

                        cpx.AddEq(nrm, 1);
                    }
                    else if (ct == CT.LI)
                    {
                        if (tau != null)
                        {
                            for (int _j = 0; _j < n; _j++)
                            {
                                tau[_j].UB = 1;
                            }
                        }
                        else
                        {
                            for (int _j = 0; _j < n; _j++)
                            {
                                int j = bin_vars[_j];
                                ILinearNumExpr tau_expr = cpx.LinearNumExpr();
                                tau_expr.AddTerms(pj_[_j], instance.Slices[j].b_);
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                    tau_expr.AddTerms(pj_vi[_j], instance.Slices[j].b_vi);
                                cpx.AddLe(tau_expr, 1);
                            }
                        }
                    }
                    else if (ct == CT.MIS)
                    {
                        ILinearNumExpr nrm = cpx.LinearNumExpr();
                        for (int _j = 0; _j < n; _j++)
                        {
                            int j = bin_vars[_j];
                            nrm.AddTerms(pj_[_j], Enumerable.Repeat(1.0, instance.Slices[j].NRows_).ToArray());
                            if (ivi && instance.Slices[j].NRows_vi > 0)
                                nrm.AddTerms(pj_vi[_j], Enumerable.Repeat(1.0, instance.Slices[j].NRows_vi).ToArray());
                        }

                        cpx.AddEq(nrm, 1);
                    }
                    else
                    {
                        throw new ArgumentException("Not supported");
                    }
                }

                ILinearNumExpr obj = cpx.LinearNumExpr();
                for (int i = 0; i < instance.NRows0; i++)
                {
                    if (instance.b0[i] != 0)
                    {
                        obj.AddTerm(pi[i], instance.b0[i]);
                    }
                }

                if (tsr0)
                    cpx.AddLe(cpx.ScalProd(pi, instance.b0), 1);
                if (tau != null)
                {
                    for (int _j = 0; _j < n; _j++)
                    {
                        int j = bin_vars[_j];
                        obj.AddTerm(-y[j], tau[_j]);
                    }
                }
                else
                {
                    for (int _j = 0; _j < n; _j++)
                    {
                        int j = bin_vars[_j];
                        obj.AddTerms(instance.Slices[j].b_.Times(-y[j]), pj_[_j]);
                        if (ivi && instance.Slices[j].NRows_vi > 0)
                            obj.AddTerms(instance.Slices[j].b_vi.Times(-y[j]), pj_vi[_j]);
                    }
                }

                objective = cpx.AddMaximize(obj);
                cy = y.ToArray();
            }

            public Solution Solve(double[] y, double th)
            {
                bool just_setup = false;
                if (cpx == null)
                {
                    Setup(y);
                    just_setup = true;
                }

                int n = y.Length;
                if (!just_setup)
                {
                    for (int j = 0; j < n; j++)
                    {
                        if (Math.Abs(y[j] - cy[j]) > th)
                        {
                            if (tau != null)
                                cpx.SetLinearCoef(objective, tau[j], -y[j]);
                            else
                            {
                                cpx.SetLinearCoefs(objective, instance.Slices[j].b_.Times(-y[j]), pj_[j]);
                                if (ivi && instance.Slices[j].NRows_vi > 0)
                                    cpx.SetLinearCoefs(objective, instance.Slices[j].b_vi.Times(-y[j]), pj_vi[j]);
                            }

                            cy[j] = y[j];
                        }
                    }
                }

                double start = cpx.GetTime();
                if (!cpx.Solve())
                {
                    return null;
                }

                Solution solution = new Solution();
                solution.ObjValue = cpx.ObjValue;
                solution.TimeI = cpx.GetTime() - start;
                if (ct == CT.C)
                {
                    throw new System.ArgumentException();
                }
                else
                {
                    solution.Pi0 = 0;
                    solution.YObjValue = solution.ObjValue;
                }

                solution.Pi = cpx.GetValues(pi);
                solution.Pj_ = new double[n][];
                for (int j = 0; j < n; j++)
                    solution.Pj_[j] = cpx.GetValues(pj_[j]);
                if (ivi)
                {
                    solution.Pj_vi = new double[n][];
                    for (int j = 0; j < n; j++)
                    {
                        if (instance.Slices[j].NRows_vi > 0)
                            solution.Pj_vi[j] = cpx.GetValues(pj_vi[j]);
                    }
                }

                if (tau != null)
                {
                    solution.Tau = new double[n];
                    for (int j = 0; j < n; j++)
                        solution.Tau[j] = cpx.GetValue(tau[j]);
                }

                return solution;
            }

            ~Ph0()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }

            public void Dispose()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }
        }

        public class PhII : IDisposable
        {
            Cplx cpx;
            INumVar[] pj_;
            INumVar[] pj_vi;
            IRange[] cnts;
            IObjective objective;
            Sliced.Info instance;
            double[] f;
            bool ivi;
            public PhII(Generic.Block block, bool ivi)
            {
                this.instance = block.SliceInfo;
                this.f = block.f;
                this.ivi = ivi;
            }

            public void Separate(List<int> J0, Solution solution)
            {
                if (ivi && solution.Pj_vi == null)
                    solution.Pj_vi = new double[f.Length][];
                if (this.cpx == null)
                {
                    this.cpx = new Cplx(true);
                    var sl = instance.Slices[0];
                    pj_ = pj_ = cpx.NumVarArray(sl.NRows_, 0, double.MaxValue, Enumerable.Range(0, sl.NRows_).Select(i => string.Format("pj_.{0}", i)).ToArray());
                    ILinearNumExpr obj = cpx.LinearNumExpr();
                    obj.AddTerms(pj_, sl.b_);
                    if (ivi && sl.NRows_vi > 0)
                    {
                        pj_vi = cpx.NumVarArray(sl.NRows_vi, 0, double.MaxValue, Enumerable.Range(0, sl.NRows_vi).Select(i => string.Format("pj_vi.{0}", i)).ToArray());
                        obj.AddTerms(pj_vi, sl.b_vi);
                    }

                    double[] rhss = new double[sl.NVars];
                    cnts = new IRange[sl.NVars];
                    for (int l = 0; l < sl.NVars; l++)
                    {
                        double rhs = -solution.Pi0 * sl.C[l];
                        var col = sl.A0.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            rhs += col.Values[_i] * solution.Pi[i];
                        }

                        rhss[l] = rhs;
                        ILinearNumExpr cnt = cpx.LinearNumExpr();
                        col = sl.A_.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cnt.AddTerm(pj_[i], v);
                        }

                        if (ivi && sl.NRows_vi > 0)
                        {
                            col = sl.A_vi.Columns[l];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                double v = col.Values[_i];
                                cnt.AddTerm(pj_vi[i], v);
                            }
                        }

                        cnts[l] = cpx.AddGe(cnt, rhs);
                    }

                    objective = cpx.AddMinimize(obj);
                }

                foreach (int j in J0)
                {
                    var sl = instance.Slices[j];
                    if (pj_.Length != sl.NRows_)
                        throw new ArgumentException();
                    cpx.SetLinearCoefs(objective, pj_, sl.b_);
                    if (ivi && sl.NRows_vi > 0)
                    {
                        if (pj_vi.Length != sl.NRows_vi)
                            throw new ArgumentException();
                        cpx.SetLinearCoefs(objective, pj_vi, sl.b_vi);
                    }

                    if (cnts.Length != sl.NVars)
                        throw new ArgumentException();
                    double[] rhss = new double[sl.NVars];
                    for (int l = 0; l < sl.NVars; l++)
                    {
                        double rhs = -solution.Pi0 * sl.C[l];
                        var col = sl.A0.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            rhs += col.Values[_i] * solution.Pi[i];
                        }

                        rhss[l] = rhs;
                        cnts[l].LB = rhs;
                        col = sl.A_.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cpx.SetLinearCoef(cnts[l], pj_[i], v);
                        }

                        if (ivi && sl.NRows_vi > 0)
                        {
                            col = sl.A_vi.Columns[l];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                double v = col.Values[_i];
                                cpx.SetLinearCoef(cnts[l], pj_vi[i], v);
                            }
                        }
                    }

                    double start = cpx.GetTime();
                    if (cpx.Solve())
                    {
                        var old_Pj_ = solution.Pj_[j] == null ? null : solution.Pj_[j].ToArray();
                        var old_Pj_vi = solution.Pj_vi[j] == null ? null : solution.Pj_vi[j].ToArray();
                        double old_coef_j = old_Pj_ == null ? 0 : old_Pj_.Prod(sl.b_);
                        if (sl.NRows_vi > 0 && old_Pj_vi != null)
                            old_coef_j += old_Pj_vi.Prod(sl.b_vi);
                        solution.TimeII += cpx.GetTime() - start;
                        solution.Pj_[j] = cpx.GetValues(pj_);
                        if (ivi && sl.NRows_vi > 0)
                            solution.Pj_vi[j] = cpx.GetValues(pj_vi);
                        if (old_Pj_ != null && solution.Tau != null)
                        {
                            double old_tau = solution.Tau[j];
                            solution.Tau[j] = cpx.ObjValue - solution.Pi0 * f[j];
                            if (old_tau < solution.Tau[j] - 1e-10)
                                Console.WriteLine("what?");
                        }
                    }
                }
            }

            ~PhII()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }

            public void Dispose()
            {
                if (cpx != null)
                    cpx.Clear(true);
            }
        }
    }
}
