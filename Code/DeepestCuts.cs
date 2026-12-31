// Euclidean projection models used by the deepest-cut routines.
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
    public partial class Generic
    {
        public class MPPro : IDisposable
        {
            Instance instance;
            Cplx cplex;
            INumVar e;
            INumVar[] y;
            IRange cut;
            IRange de;
            IRange[] dyp;
            IRange[] dyn;
            List<IRange> cuts;
            List<IRange> excuts;
            List<Benders.CInf> cis;
            List<Benders.CInf> excis;
            int q;
            public MPPro(Instance instance, Benders.CInf ci, double[] tiy, double tie, int q, bool add_box, bool add_D, double denoise)
            {
                this.instance = instance;
                this.q = q;
                cplex = new Cplx(true);
                if (q != 2)
                {
                    cplex.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Dual);
                    cplex.SetParam(Cplex.Param.Preprocessing.Presolve, false);
                }

                int n = instance.BV.Length;
                e = cplex.NumVar(double.MinValue, double.MaxValue, "e");
                var ed = cplex.NumVar(0, double.MaxValue, "e");
                y = cplex.NumVarArray(n, 0, add_box ? 1 : double.MaxValue, Enumerable.Range(0, n).Select(j => "y." + j).ToArray());
                ILinearNumExpr eexpr = cplex.LinearNumExpr();
                eexpr.AddTerm(ed, 1);
                eexpr.AddTerm(e, -1);
                de = cplex.AddEq(eexpr, -tie);
                if (q == int.MaxValue)
                {
                    INumVar dist = cplex.NumVar(0, double.MaxValue);
                    cplex.AddMinimize(dist);
                    cplex.AddGe(dist, ed);
                    dyp = new IRange[n];
                    dyn = new IRange[n];
                    for (int j = 0; j < n; j++)
                    {
                        ILinearNumExpr dy_1 = cplex.LinearNumExpr();
                        dy_1.AddTerm(dist, 1);
                        dy_1.AddTerm(y[j], -1);
                        dyp[j] = cplex.AddGe(dy_1, -tiy[j]);
                        ILinearNumExpr dy_2 = cplex.LinearNumExpr();
                        dy_2.AddTerm(dist, 1);
                        dy_2.AddTerm(y[j], 1);
                        dyn[j] = cplex.AddGe(dy_2, tiy[j]);
                    }
                }
                else if (q == 2)
                {
                    INumVar[] d = cplex.NumVarArray(n, double.MinValue, double.MaxValue);
                    IQuadNumExpr dist = cplex.QuadNumExpr();
                    dist.AddTerm(1, ed, ed);
                    dyp = new IRange[n];
                    dyn = null;
                    for (int j = 0; j < n; j++)
                    {
                        dist.AddTerm(1, d[j], d[j]);
                        ILinearNumExpr dy_1 = cplex.LinearNumExpr();
                        dy_1.AddTerm(d[j], 1);
                        dy_1.AddTerm(y[j], -1);
                        dyp[j] = cplex.AddEq(dy_1, -tiy[j]);
                    }

                    cplex.AddMinimize(dist);
                }
                else if (q == 1)
                {
                    ILinearNumExpr dist = cplex.LinearNumExpr();
                    INumVar[] d = cplex.NumVarArray(n, 0, double.MaxValue);
                    dist.AddTerm(1, ed);
                    dyp = new IRange[n];
                    dyn = new IRange[n];
                    for (int j = 0; j < n; j++)
                    {
                        dist.AddTerm(1, d[j]);
                        ILinearNumExpr dy_1 = cplex.LinearNumExpr();
                        dy_1.AddTerm(d[j], 1);
                        dy_1.AddTerm(y[j], -1);
                        dyp[j] = cplex.AddGe(dy_1, -tiy[j]);
                        ILinearNumExpr dy_2 = cplex.LinearNumExpr();
                        dy_2.AddTerm(d[j], 1);
                        dy_2.AddTerm(y[j], 1);
                        dyn[j] = cplex.AddGe(dy_2, tiy[j]);
                    }

                    cplex.AddMinimize(dist);
                }
                else
                {
                    throw new System.ArgumentException();
                }

                if (add_D && instance.D != null)
                {
                    for (int i = 0; i < instance.D.RowCount; i++)
                    {
                        double constraint_fudge = 0;
                        ILinearNumExpr expr = cplex.LinearNumExpr();
                        for (int _j = 0; _j < instance.D.Rows[i].NonZeroEntries.Count; _j++)
                        {
                            int j = instance.D.Rows[i].NonZeroEntries[_j];
                            double v = instance.D.Rows[i].Values[_j];
                            expr.AddTerm(y[j], v);
                            constraint_fudge += denoise * v;
                        }

                        cplex.AddGe(expr, instance.d[i] + constraint_fudge);
                    }
                }

                cut = ci.ToCut(cplex, y, e, 0);
                cplex.Add(cut);
                cuts = new List<IRange>();
                cuts.Add(cut);
                cis = new List<Benders.CInf>();
                cis.Add(ci.Clone());
            }

            public Benders.CInf Solve(out double obj_val, out double time, out double ep, out double[] yp, out double[] betas, bool re_cut)
            {
                double start = cplex.GetCplexTime();
                obj_val = time = ep = -1;
                yp = null;
                betas = null;
                Benders.CInf ci = null;
                if (cplex.Solve())
                {
                    obj_val = cplex.ObjValue;
                    time = cplex.GetCplexTime() - start;
                    ep = cplex.GetValue(e);
                    yp = cplex.GetValues(y);
                    betas = cplex.GetDuals(cuts.ToArray());
                    if (re_cut)
                    {
                        int n = yp.Length;
                        double rhs = 0;
                        double ec_beta = 0;
                        double[] tau_beta = new double[n];
                        for (int c = 0; c < cuts.Count; c++)
                        {
                            rhs += cis[c].RHS * betas[c];
                            ec_beta += cis[c].E * betas[c];
                            for (int j = 0; j < n; j++)
                            {
                                tau_beta[j] += cis[c].Y[j] * betas[c];
                            }
                        }

                        ci = new Benders.CInf(ec_beta, tau_beta, rhs, true);
                    }
                }

                return ci;
            }

            public void UpdateCut(Benders.CInf ci)
            {
                cplex.SetLinearCoef(cut, e, ci.E);
                cplex.SetLinearCoefs(cut, y, ci.Y);
                cut.SetBounds(ci.RHS, double.MaxValue);
            }

            public void AddCut(Benders.CInf ci)
            {
                var new_cut = ci.ToCut(cplex, y, e, 0);
                cplex.Add(new_cut);
                cuts.Add(new_cut);
                cis.Add((Benders.CInf)(ci.Clone()));
            }

            public void UpdatePoint(double[] tiy, double tie)
            {
                de.SetBounds(-tie, -tie);
                if (q == 2)
                {
                    for (int j = 0; j < tiy.Length; j++)
                    {
                        dyp[j].SetBounds(-tiy[j], -tiy[j]);
                    }
                }
                else
                {
                    for (int j = 0; j < tiy.Length; j++)
                    {
                        dyp[j].LB = -tiy[j];
                        dyn[j].LB = tiy[j];
                    }
                }
            }

            public void Dispose()
            {
                if (cplex != null)
                    cplex.Clear();
            }

            internal void ClearCuts(double[] tiy, double tie)
            {
                if (tiy == null)
                {
                    foreach (var c in cuts)
                    {
                        cplex.Remove(c);
                    }

                    cuts.Clear();
                    cis.Clear();
                }
                else
                {
                    int ccount = cis.Count;
                    List<IRange> ex_cuts = new List<IRange>();
                    List<Benders.CInf> ex_cis = new List<Benders.CInf>();
                    for (int c = cis.Count - 1; c >= 0; c--)
                    {
                        double lhs = cis[c].LHS(tiy, tie);
                        if ((lhs / cis[c].RHS) > 0.99)
                        {
                            ex_cuts.Add(cuts[c]);
                            ex_cis.Add(cis[c]);
                            cplex.Remove(cuts[c]);
                            cuts.RemoveAt(c);
                            cis.RemoveAt(c);
                        }
                    }

                    Console.WriteLine();
                    int old_cuts = 0;
                    int ccount2 = cis.Count;
                    if (excis == null)
                    {
                        excis = ex_cis;
                        excuts = ex_cuts;
                    }
                    else
                    {
                        List<IRange> rec_cuts = new List<IRange>();
                        List<Benders.CInf> rec_cis = new List<Benders.CInf>();
                        for (int c = excis.Count - 1; c >= 0; c--)
                        {
                            double lhs = excis[c].LHS(tiy, tie);
                            if (Math.Abs(lhs / excis[c].RHS) < 1.01)
                            {
                                rec_cuts.Add(excuts[c]);
                                rec_cis.Add(excis[c]);
                                cplex.Add(excuts[c]);
                                excuts.RemoveAt(c);
                                excis.RemoveAt(c);
                                old_cuts++;
                            }
                        }

                        excuts.AddRange(ex_cuts);
                        excis.AddRange(ex_cis);
                        cuts.AddRange(rec_cuts);
                        cis.AddRange(rec_cis);
                    }
                }
            }
        }

        /// <summary>
        /// 黎曼投影模型: min (x-x*)' S (x-x*)  s.t. 所有割约束, 0≤y≤1
        /// 对角缩放: S[i,j] = M[i,j] / sqrt(M[i,i]*M[j,j]) 消除数值范围差异
        /// 缩放后 S 的对角线全部为1，条件数大幅降低
        /// normalize=true 时使用归一化 S（RiemannNorm 割）
        /// normalize=false 时也做缩放（所有黎曼割的默认行为，修复 infeasible 问题）
        /// </summary>
        /// <summary>
        /// 持久化黎曼投影模型: min d^T M d  s.t. 割约束, 0≤y≤1
        /// 支持 UpdatePoint / UpdateMetric / ClearCuts 增量更新，避免每次回调重建 CPLEX 模型
        /// </summary>
        public class MPProM : IDisposable
        {
            Cplx cplex;
            INumVar eg;
            INumVar[] e;
            INumVar[] y;
            IRange[] de;
            IRange[] dyp;
            IRange[] dyn;
            int q;
            bool gr;
            double[] bps;
            List<IRange>[] cuts;
            List<IRange>[] excuts;
            IRange[] cct;
            List<Benders.CInf>[] cis;
            List<Benders.CInf>[] excis;
            public MPProM(Instance instance, List<int> Ks, Benders.CInf[] cis, double[] tiy, double[] tie, int q, bool gr, bool add_box, bool add_D, double denoise)
            {
                this.q = q;
                this.gr = gr;
                cplex = new Cplx(true);
                if (q != 2)
                {
                    cplex.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Dual);
                    cplex.SetParam(Cplex.Param.Preprocessing.Presolve, false);
                }

                int n = instance.BV.Length;
                if (Ks == null)
                    Ks = Enumerable.Range(0, instance.K).ToList();
                int _K = Ks.Count;
                e = cplex.NumVarArray(_K, double.MinValue, double.MaxValue, Ks.Select(k => "e." + k).ToArray());
                y = cplex.NumVarArray(n, 0, add_box ? 1 : double.MaxValue, instance.BV.Select(j => "y." + j).ToArray());
                INumVar[] ed;
                if (gr)
                {
                    eg = cplex.NumVar(double.MinValue, double.MaxValue, "e");
                    bps = Ks.Select(k => instance.Blocks[k].P).ToArray();
                    double tieg = bps.Prod(tie);
                    cplex.AddEq(eg, cplex.ScalProd(bps, e));
                    ed = cplex.NumVarArray(1, 0, double.MaxValue, new[] { "de" });
                    ILinearNumExpr eexpr = cplex.LinearNumExpr();
                    eexpr.AddTerm(ed[0], 1);
                    eexpr.AddTerm(eg, -1);
                    de = new[]
                    {
                        cplex.AddEq(eexpr, -tieg)
                    };
                }
                else
                {
                    ed = ed = cplex.NumVarArray(_K, 0, double.MaxValue, Ks.Select(k => "de." + k).ToArray());
                    de = new IRange[_K];
                    for (int _k = 0; _k < _K; _k++)
                    {
                        ILinearNumExpr eexpr = cplex.LinearNumExpr();
                        eexpr.AddTerm(ed[_k], 1);
                        eexpr.AddTerm(e[_k], -1);
                        de[_k] = cplex.AddEq(eexpr, -tie[_k]);
                    }
                }

                if (q == int.MaxValue)
                {
                    INumVar dist = cplex.NumVar(0, double.MaxValue);
                    cplex.AddMinimize(dist);
                    if (gr)
                        cplex.AddGe(dist, ed[0]);
                    else
                    {
                        for (int _k = 0; _k < _K; _k++)
                            cplex.AddGe(dist, ed[_k]);
                    }

                    dyp = new IRange[n];
                    dyn = new IRange[n];
                    for (int j = 0; j < n; j++)
                    {
                        ILinearNumExpr dy_1 = cplex.LinearNumExpr();
                        dy_1.AddTerm(dist, 1);
                        dy_1.AddTerm(y[j], -1);
                        dyp[j] = cplex.AddGe(dy_1, -tiy[j]);
                        ILinearNumExpr dy_2 = cplex.LinearNumExpr();
                        dy_2.AddTerm(dist, 1);
                        dy_2.AddTerm(y[j], 1);
                        dyn[j] = cplex.AddGe(dy_2, tiy[j]);
                    }
                }
                else if (q == 2)
                {
                    INumVar[] d = cplex.NumVarArray(n, double.MinValue, double.MaxValue);
                    IQuadNumExpr dist = cplex.QuadNumExpr();
                    if (gr)
                        dist.AddTerm(1, ed[0], ed[0]);
                    else
                    {
                        for (int k = 0; k < _K; k++)
                            dist.AddTerm(1, ed[k], ed[k]);
                    }

                    dyp = new IRange[n];
                    dyn = null;
                    for (int j = 0; j < n; j++)
                    {
                        dist.AddTerm(1, d[j], d[j]);
                        ILinearNumExpr dy_1 = cplex.LinearNumExpr();
                        dy_1.AddTerm(d[j], 1);
                        dy_1.AddTerm(y[j], -1);
                        dyp[j] = cplex.AddEq(dy_1, -tiy[j]);
                    }

                    cplex.AddMinimize(dist);
                }
                else if (q == 1)
                {
                    ILinearNumExpr dist = cplex.LinearNumExpr();
                    INumVar[] d = cplex.NumVarArray(n, 0, double.MaxValue);
                    if (gr)
                        dist.AddTerm(1, ed[0]);
                    else
                    {
                        for (int _k = 0; _k < _K; _k++)
                            dist.AddTerm(1, ed[_k]);
                    }

                    dyp = new IRange[n];
                    dyn = new IRange[n];
                    for (int j = 0; j < n; j++)
                    {
                        dist.AddTerm(1, d[j]);
                        ILinearNumExpr dy_1 = cplex.LinearNumExpr();
                        dy_1.AddTerm(d[j], 1);
                        dy_1.AddTerm(y[j], -1);
                        dyp[j] = cplex.AddGe(dy_1, -tiy[j]);
                        ILinearNumExpr dy_2 = cplex.LinearNumExpr();
                        dy_2.AddTerm(d[j], 1);
                        dy_2.AddTerm(y[j], 1);
                        dyn[j] = cplex.AddGe(dy_2, tiy[j]);
                    }

                    cplex.AddMinimize(dist);
                }
                else
                {
                    throw new System.ArgumentException();
                }

                if (add_D && instance.D != null)
                {
                    for (int i = 0; i < instance.D.RowCount; i++)
                    {
                        double constraint_fudge = 0;
                        ILinearNumExpr expr = cplex.LinearNumExpr();
                        for (int _j = 0; _j < instance.D.Rows[i].NonZeroEntries.Count; _j++)
                        {
                            int j = instance.D.Rows[i].NonZeroEntries[_j];
                            double v = instance.D.Rows[i].Values[_j];
                            expr.AddTerm(y[j], v);
                            constraint_fudge += denoise * v;
                        }

                        cplex.AddGe(expr, instance.d[i] + constraint_fudge);
                    }
                }

                cuts = new List<IRange>[_K];
                excuts = new List<IRange>[_K];
                this.cis = new List<Benders.CInf>[_K];
                excis = new List<Benders.CInf>[_K];
                cct = new IRange[_K];
                for (int _k = 0; _k < _K; _k++)
                {
                    cuts[_k] = new List<IRange>();
                    this.cis[_k] = new List<Benders.CInf>();
                    if (cis[_k] == null)
                        continue;
                    if (cis[_k].E > 0 && !cis[_k].ContainsF)
                        throw new System.Exception("Check the cut");
                    cct[_k] = cis[_k].ToCut(cplex, y, e[_k], 0);
                    cplex.Add(cct[_k]);
                    cuts[_k].Add(cct[_k]);
                    this.cis[_k].Add(cis[_k].Clone());
                }
            }

            public Benders.CInf[] Solve(out double obj_val, out double time, out double[] ep, out double[] yp, out double[][] betas, bool re_cut)
            {
                double start = cplex.GetCplexTime();
                obj_val = time = -1;
                yp = null;
                ep = null;
                betas = null;
                Benders.CInf[] dci = null;
                if (cplex.Solve())
                {
                    obj_val = cplex.ObjValue;
                    time = cplex.GetCplexTime() - start;
                    ep = cplex.GetValues(e);
                    yp = cplex.GetValues(y);
                    int n = yp.Length;
                    int _K = ep.Length;
                    betas = new double[_K][];
                    for (int _k = 0; _k < _K; _k++)
                        betas[_k] = cplex.GetDuals(cuts[_k].ToArray());
                    if (re_cut)
                    {
                        dci = new Benders.CInf[_K];
                        for (int _k = 0; _k < _K; _k++)
                        {
                            var cis = this.cis[_k];
                            if (cis.Count == 0)
                                continue;
                            var bts = betas[_k];
                            double rhs = 0;
                            double ec_beta = 0;
                            double[] tau_beta = new double[n];
                            for (int c = 0; c < cis.Count; c++)
                            {
                                rhs += cis[c].RHS * bts[c];
                                ec_beta += cis[c].E * bts[c];
                                for (int j = 0; j < n; j++)
                                {
                                    tau_beta[j] += cis[c].Y[j] * bts[c];
                                }
                            }

                            dci[_k] = new Benders.CInf(ec_beta, tau_beta, rhs, true);
                        }
                    }
                }

                return dci;
            }

            public void AddCut(Benders.CInf ci, int _k)
            {
                if (ci.E > 0 & !ci.ContainsF)
                    throw new System.Exception("Check the cut");
                var new_cut = ci.ToCut(cplex, y, e[_k], 0);
                cplex.Add(new_cut);
                cuts[_k].Add(new_cut);
                cis[_k].Add(ci.Clone());
            }

            public void UpdatePoint(double[] tiy, double[] tie)
            {
                int _K = tie.Length;
                if (gr)
                {
                    double tieg = tie.Prod(bps);
                    de[0].SetBounds(-tieg, -tieg);
                }
                else
                {
                    for (int _k = 0; _k < _K; _k++)
                        de[_k].SetBounds(-tie[_k], -tie[_k]);
                }

                if (q == 2)
                {
                    for (int j = 0; j < tiy.Length; j++)
                        dyp[j].SetBounds(-tiy[j], -tiy[j]);
                }
                else
                {
                    for (int j = 0; j < tiy.Length; j++)
                    {
                        dyp[j].LB = -tiy[j];
                        dyn[j].LB = tiy[j];
                    }
                }
            }

            public void Dispose()
            {
                if (cplex != null)
                    cplex.Clear();
            }

            internal void ClearCuts(double[] tiy, double[] tie)
            {
                for (int _k = 0; _k < tie.Length; _k++)
                {
                    var cis = this.cis[_k];
                    if (tiy == null)
                    {
                        foreach (var c in cuts[_k])
                            cplex.Remove(c);
                        cuts[_k].Clear();
                        cis.Clear();
                    }
                    else
                    {
                        int ccount = cis.Count;
                        List<IRange> ex_cuts = new List<IRange>();
                        List<Benders.CInf> ex_cis = new List<Benders.CInf>();
                        for (int c = cis.Count - 1; c >= 0; c--)
                        {
                            if (cis[c].E > 0 && !cis[c].ContainsF)
                                throw new System.Exception("Check the cut");
                            double lhs = cis[c].LHS(tiy, tie[_k]);
                            if ((lhs / cis[c].RHS) > 0.99)
                            {
                                ex_cuts.Add(cuts[_k][c]);
                                ex_cis.Add(cis[c]);
                                cplex.Remove(cuts[_k][c]);
                                cuts[_k].RemoveAt(c);
                                cis.RemoveAt(c);
                            }
                        }

                        Console.WriteLine();
                        int old_cuts = 0;
                        int ccount2 = cis.Count;
                        if (excis[_k] == null)
                        {
                            excis[_k] = ex_cis;
                            excuts[_k] = ex_cuts;
                        }
                        else
                        {
                            List<IRange> rec_cuts = new List<IRange>();
                            List<Benders.CInf> rec_cis = new List<Benders.CInf>();
                            for (int c = excis[_k].Count - 1; c >= 0; c--)
                            {
                                double lhs = excis[_k][c].LHS(tiy, tie[_k]);
                                if (Math.Abs(lhs / excis[_k][c].RHS) < 1.01)
                                {
                                    rec_cuts.Add(excuts[_k][c]);
                                    rec_cis.Add(excis[_k][c]);
                                    cplex.Add(excuts[_k][c]);
                                    excuts[_k].RemoveAt(c);
                                    excis[_k].RemoveAt(c);
                                    old_cuts++;
                                }
                            }

                            excuts[_k].AddRange(ex_cuts);
                            excis[_k].AddRange(ex_cis);
                            cuts[_k].AddRange(rec_cuts);
                            cis.AddRange(rec_cis);
                        }
                    }
                }
            }
        }

        public class PSol
        {
            public double[] Y { get; set; }
            public double[][] X { get; set; }
            public double Time { get; set; }
            public double ObjValue { get; set; }
            public double Gap { get; set; }
        }

        public static PSol SolveMIP(Instance instance, double tlim)
        {
            Cplx cplex = new Cplx(false, true);
            cplex.SetParam(Cplex.Param.ClockType, 1);
            if (tlim > 0)
                cplex.SetParam(Cplex.Param.TimeLimit, tlim);
            INumVar[] y = cplex.NumVarArray(instance.BV.Length, 0, 1, NumVarType.Bool);
            INumVar[][] x = new INumVar[instance.K][];
            for (int k = 0; k < instance.K; k++)
                x[k] = cplex.NumVarArray(instance.CV.Length, 0, double.MaxValue);
            ILinearNumExpr obj = cplex.LinearNumExpr();
            if (instance.f != null)
                obj.AddTerms(instance.f, y);
            for (int k = 0; k < instance.K; k++)
            {
                obj.AddTerms(instance.Blocks[k].c.Times(instance.Blocks[k].P), x[k]);
                foreach (int i in instance.CR)
                {
                    ILinearNumExpr cnt = cplex.LinearNumExpr();
                    if (instance.Blocks[k].A.Rows[i] != null)
                    {
                        var row = instance.Blocks[k].A.Rows[i];
                        for (int _l = 0; _l < row.NonZeroEntries.Count; _l++)
                        {
                            int l = row.NonZeroEntries[_l];
                            double v = row.Values[_l];
                            cnt.AddTerm(v, x[k][l]);
                        }
                    }

                    if (instance.Blocks[k].B.Rows[i] != null)
                    {
                        var row = instance.Blocks[k].B.Rows[i];
                        for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                        {
                            int j = row.NonZeroEntries[_j];
                            double v = row.Values[_j];
                            cnt.AddTerm(v, y[j]);
                        }
                    }

                    cplex.AddGe(cnt, instance.Blocks[k].b[i]);
                }
            }

            if (instance.D != null)
            {
                for (int i = 0; i < instance.D.RowCount; i++)
                {
                    ILinearNumExpr expr = cplex.LinearNumExpr();
                    for (int _j = 0; _j < instance.D.Rows[i].NonZeroEntries.Count; _j++)
                    {
                        int j = instance.D.Rows[i].NonZeroEntries[_j];
                        double v = instance.D.Rows[i].Values[_j];
                        expr.AddTerm(y[j], v);
                    }

                    cplex.AddGe(expr, instance.d[i]);
                }
            }

            cplex.AddMinimize(obj);
            PSol sol = null;
            double start = cplex.GetTime();
            if (cplex.Solve())
            {
                sol = new PSol();
                sol.ObjValue = cplex.ObjValue;
                sol.Time = cplex.GetTime() - start;
                sol.Y = cplex.GetValues(y);
                sol.X = new double[instance.K][];
                for (int k = 0; k < instance.K; k++)
                    sol.X[k] = cplex.GetValues(x[k]);
                sol.Gap = cplex.GetMIPRelativeGap();
            }

            cplex.Clear();
            return sol;
        }

        public static double[] ProduceCKP(Instance instance, bool adjust_costs, double epsilon, out double[] obj_vals)
        {
            Cplx cplex = new Cplx(false);
            int n = instance.BV.Length;
            int K = instance.K;
            double[] y = new double[n];
            double[][] y_k = new double[K][];
            obj_vals = new double[K];
            for (int k = 0; k < K; k++)
            {
                var kp_inf = instance.Blocks[k].KPInfo;
                cplex.ClearModel();
                var x = new INumVar[n][];
                for (int j = 0; j < n; j++)
                {
                    x[j] = cplex.NumVarArray(kp_inf.Slices[j].NVars, 0, 1 - epsilon, Enumerable.Range(0, kp_inf.Slices[j].NVars).Select(l => string.Format("x{0}.{1}", j, l)).ToArray());
                }

                ILinearNumExpr obj = cplex.LinearNumExpr();
                for (int j = 0; j < n; j++)
                {
                    double[] adjusted_c = kp_inf.Slices[j].C.ToArray();
                    if (adjust_costs)
                        for (int l = 0; l < kp_inf.Slices[j].NVars; l++)
                            adjusted_c[l] += kp_inf.Slices[j].D[l] * instance.Blocks[k].f[j] / kp_inf.Slices[j].Cap;
                    obj.AddTerms(adjusted_c, x[j]);
                }

                cplex.AddMinimize(obj);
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

                    cplex.AddGe(ct, kp_inf.b0[i]);
                }

                for (int j = 0; j < n; j++)
                {
                    var sl = kp_inf.Slices[j];
                    var sup_j = cplex.LinearNumExpr();
                    sup_j.AddTerms(sl.D, x[j]);
                    cplex.AddLe(sup_j, sl.Cap * (1 - epsilon));
                }

                if (cplex.Solve())
                {
                    obj_vals[k] = cplex.ObjValue;
                    y_k[k] = new double[n];
                    for (int j = 0; j < n; j++)
                    {
                        var x_sol = cplex.GetValues(x[j]);
                        y_k[k][j] = x_sol.Prod(instance.Blocks[k].KPInfo.Slices[j].D) / instance.Blocks[k].KPInfo.Slices[j].Cap;
                        double x_max = x_sol.Max();
                        if (x_max > y_k[k][j])
                            y_k[k][j] = x_max;
                        if (y_k[k][j] > y[j])
                            y[j] = y_k[k][j];
                    }
                }
                else
                {
                    return null;
                }
            }

            cplex.Clear();
            return y;
        }
    }
}
