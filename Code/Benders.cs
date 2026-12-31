// Master callbacks, model data and subproblem solves.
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
        public class Master : IDisposable
        {
            public Cplx cplex;
            public INumVar[] y;
            public INumVar[] e;
            public List<IRange> Cuts;
            public Master(Generic.Instance instance, double scale, List<Generic.Benders.CInf>[] ics, bool relax)
            {
                cplex = new Cplx();
                y = new INumVar[instance.BV.Length];
                e = new INumVar[instance.K];
                Cuts = new List<IRange>();
                CreateMasterILP(cplex, instance, y, e, scale, relax);
                if (ics != null)
                {
                    for (int k = 0; k < instance.K; k++)
                    {
                        if (ics[k] == null)
                            continue;
                        foreach (var ci in ics[k])
                        {
                            var cut = ci.ToCut(cplex, y, e[k]);
                            cplex.Add(cut);
                            Cuts.Add(cut);
                        }
                    }
                }
            }

            public void AddCuts(List<IRange> cuts)
            {
                foreach (var cut in cuts)
                {
                    cplex.Add(cut);
                    Cuts.Add(cut);
                }
            }

            public void Dispose()
            {
                if (cplex != null)
                    cplex.Clear();
            }
        }

        public class BendersLazyConsCallback : Cplex.LazyConstraintCallback, IDisposable
        {
            internal Master master;
            internal Generic.Benders.SP[] sps;
            internal Generic.MPProM mppc;
            internal Generic.Instance instance;
            internal ParameterSet parameters;
            internal SharedObjects sharedObjects;
            double pi0_max;
            double lpi0 = -1;
            double th;
            double cv;
            internal BendersLazyConsCallback(Master master, Generic.Instance instance, ParameterSet parameters, Generic.Benders.SP[] sps, SharedObjects sharedObjects, double pi0_max, double th, double cv)
            {
                this.master = master;
                this.instance = instance;
                this.sps = sps;
                this.parameters = parameters;
                this.sharedObjects = sharedObjects;
                this.pi0_max = pi0_max;
                this.th = th;
                this.cv = cv;
            }

            public override void Main()
            {
                if (sharedObjects.IsHardTimeLimitReached())
                {
                    sharedObjects.ClearPendingMetricCuts();
                    Abort();
                    return;
                }

                sharedObjects.callbackCount++;
                MechanismAudit.Enter("lazy", GetBestObjValue(), GetIncumbentObjValue(), GetCurrentNodeDepth());
                using var auditCallback = new MechanismAudit.CallbackScope();
                double[] soly = GetValues(master.y);
                double[] sole = GetValues(master.e);
#if NETWORK
                if (instance.ExactOraclePoints)
                    for (int j = 0; j < soly.Length; j++)
                    {
                        double rounded = Math.Round(soly[j]);
                        if (Math.Abs(soly[j] - rounded) > 1e-5)
                            throw new InvalidOperationException("Noninteger lazy candidate");
                        soly[j] = rounded;
                    }

#endif
                MechanismAudit.Point(soly, sole, soly, sole);
                double incumbent_value = GetIncumbentObjValue();
                var node_depth = this.GetCurrentNodeDepth();
                double gap = this.GetMIPRelativeGap();
                if (node_depth == 0)
                    sharedObjects.rngs.Add(gap);
                var cuts = HandleSeparation(sharedObjects, instance, parameters, node_depth, gap, sole, soly, sps, ref mppc, master, ref lpi0, pi0_max, th, cv);
#if CHECK_EVERY_INTEGER
                // Verify every integer candidate, even if heuristic separation produced tiny cuts.
                if (parameters.ExactLazyCheck)
#else
                // Verify an integer incumbent before accepting an empty heuristic separation.
                if (parameters.ExactLazyCheck && (cuts == null || cuts.Count == 0))
#endif
                {
#if CHECK_EVERY_INTEGER
                    cuts ??= new List<IRange>();
#else
                    cuts = new List<IRange>();
#endif
                    for (int k = 0; k < instance.Blocks.Length; k++)
                    {
                        double remaining = sharedObjects.hardTimeLimitSeconds - sharedObjects.ElapsedWallSeconds();
                        if (sharedObjects.hardTimeLimitSeconds > 0 && remaining <= 0)
                        {
                            sharedObjects.hardTimeLimitHit = true;
                            Abort();
                            return;
                        }

                        sharedObjects.exactCheckCalls++;
                        var exactTimer = System.Diagnostics.Stopwatch.StartNew();
                        using (var exact = new PSep(instance, k, true, soly, sharedObjects.hardTimeLimitSeconds > 0 ? remaining : 0))
                        {
                            var certificate = exact.Separate(soly, 1.0, out double[] reducedCosts, true);
                            if (exact.LastStatus != Cplex.Status.Optimal && exact.LastStatus != Cplex.Status.Infeasible)
                            {
                                Console.WriteLine("EXACT_INCOMPLETE: status=" + exact.LastStatus + " detail=" + exact.LastDetailedStatus + " elapsed=" + sharedObjects.ElapsedWallSeconds() + " budget=" + sharedObjects.hardTimeLimitSeconds + " allocated=" + remaining);
                                if (exact.LastDetailedStatus.ToString().Contains("TimeLim"))
                                {
                                    sharedObjects.hardTimeLimitHit = true;
                                    Abort();
                                    return;
                                }

                                if (sharedObjects.IsHardTimeLimitReached())
                                {
                                    Abort();
                                    return;
                                }

                                throw new InvalidOperationException("Exact incumbent separation failed: " + exact.LastStatus);
                            }

                            if (certificate == null)
                                throw new InvalidOperationException("Exact incumbent separation returned no certificate.");
                            var ci = certificate.ToCInf(instance, k);
                            MechanismAudit.Returned(k, ci, soly, sole[k], cv, "exact_fallback", sharedObjects.IsHardTimeLimitReached());
                            if (ci.LHS(soly, sole[k]) < ci.RHS - cv)
                            {
                                MechanismAudit.Exact(k, ci);
#if NETWORK
                                sharedObjects.AddExactMetricCut(ci, ci.RHS - ci.LHS(soly, sole[k]));
#endif
                                cuts.Add(ci.ToCut(master.cplex, master.y, master.e[k]));
                                sharedObjects.exactCheckCuts++;
                            }
                        }

                        sharedObjects.exactCheckSeconds += exactTimer.Elapsed.TotalSeconds;
                    }
                }

                if (sharedObjects.IsHardTimeLimitReached())
                {
                    sharedObjects.ClearPendingMetricCuts();
                    Abort();
                    return;
                }

                if (cuts != null && cuts.Count > 0)
                {
                    int added = 0;
                    foreach (IRange cut in cuts)
                    {
                        if (cut != null)
                        {
                            Add(cut, parameters.PurgeLazy ? Cplex.CutManagement.UseCutPurge : Cplex.CutManagement.UseCutForce);
                            added++;
                        }
                    }

                    sharedObjects.cutsAddedTotal += added;
                    MechanismAudit.LastAdded = added;
                    if (added > 0)
                        sharedObjects.CommitPendingMetricCuts();
                    else
                        sharedObjects.ClearPendingMetricCuts();
                }
                else
                    sharedObjects.ClearPendingMetricCuts();
            }

            public void Dispose()
            {
                if (mppc != null)
                {
                    mppc.Dispose();
                }
            }
        }

        public class BendersUserCutCallback : Cplex.UserCutCallback, IDisposable
        {
            internal Master master;
            internal Generic.Benders.SP[] sps;
            internal Generic.MPProM mppc;
            internal Generic.Instance instance;
            internal SharedObjects sharedObjects;
            internal ParameterSet parameters;
            double pi0_max;
            double lpi0 = -1;
            internal double[] ly = null;
            internal double[] le = null;
            internal double lv = double.MinValue;
            long sf_level;
            double th;
            double cv;
            internal BendersUserCutCallback(Master master, Generic.Instance instance, ParameterSet parameters, long sf_level, Generic.Benders.SP[] sps, SharedObjects sharedObjects, double pi0_max, double th, double cv)
            {
                this.master = master;
                this.instance = instance;
                this.parameters = parameters;
                this.sps = sps;
                this.sharedObjects = sharedObjects;
                this.pi0_max = pi0_max;
                this.th = th;
                this.cv = cv;
                this.sf_level = sf_level;
            }

            public override void Main()
            {
                if (sharedObjects.IsHardTimeLimitReached())
                {
                    Abort();
                    return;
                }

                long node_depth = GetCurrentNodeDepth();
                bool afterloop = IsAfterCutLoop();
                bool is_rn = node_depth == 0;
                double gap = this.GetMIPRelativeGap();
                if (!afterloop)
                    return;
                if (node_depth > sf_level)
                    return;
                if (node_depth == 0)
                {
                    sharedObjects.rngs.Add(gap);
                    if (parameters.RooNI > 1 && parameters.RooG > 0)
                    {
                        if (sharedObjects.rngs.Count >= parameters.RooNI)
                        {
                            if (sharedObjects.rngs[sharedObjects.rngs.Count - parameters.RooNI] - sharedObjects.rngs[sharedObjects.rngs.Count - 1] < parameters.RooG)
                            {
                                this.AbortCutLoop();
                                return;
                            }
                        }
                    }
                }

                double[] ys = GetValues(master.y);
                double[] es = GetValues(master.e);
                double incumbent_value = GetIncumbentObjValue();
                if (Math.Abs(lv - incumbent_value) < th)
                {
                    if (le != null)
                    {
                        bool red = le.IsEqual(es, th) && ly.IsEqual(ys, th);
                        if (red)
                        {
                            return;
                        }
                    }
                }

                lv = incumbent_value;
                le = es.ToArray();
                ly = ys.ToArray();
                double y_epsilon = th;
                if (y_epsilon > 0)
                {
                    for (int i = 0; i < ys.Length; i++)
                    {
                        if (ys[i] <= y_epsilon)
                            ys[i] = 0;
                        else if (ys[i] >= 1 - y_epsilon)
                            ys[i] = 1;
                    }
                }

                var inty = sps[0].Inty;
                var soly = ys.ToArray();
                var sole = es.ToArray().Times(1.01);
                double weight = parameters.CT == CT.C ? parameters.GCW : parameters.WFS;
                if (inty != null && weight > 0)
                {
                    for (int j = 0; j < ys.Length; j++)
                    {
                        soly[j] = weight * inty[j] + (1 - weight) * ys[j];
                    }

                    for (int k = 0; k < instance.K; k++)
                    {
                        if (sps[k].Intq >= 0)
                        {
                            sole[k] = weight * sps[k].Intq + (1 - weight) * es[k];
                        }
                    }
                }

                MechanismAudit.Enter("user", GetBestObjValue(), GetIncumbentObjValue(), node_depth);
                using var auditCallback = new MechanismAudit.CallbackScope();
                MechanismAudit.Point(ly, le, soly, sole);
                var cuts = HandleSeparation(sharedObjects, instance, parameters, node_depth, gap, sole, soly, sps, ref mppc, master, ref lpi0, pi0_max, th, cv);
                if (sharedObjects.IsHardTimeLimitReached())
                {
                    sharedObjects.ClearPendingMetricCuts();
                    Abort();
                    return;
                }

                if (cuts != null && cuts.Count > 0)
                {
                    int added = 0;
                    foreach (IRange cut in cuts)
                    {
                        if (cut != null)
                        {
                            Add(cut, Cplex.CutManagement.UseCutPurge);
                            added++;
                        }
                    }

                    MechanismAudit.LastAdded = added;
                    if (added > 0)
                        sharedObjects.CommitPendingMetricCuts();
                    else
                        sharedObjects.ClearPendingMetricCuts();
                }
                else
                {
                    sharedObjects.ClearPendingMetricCuts();
                    AbortCutLoop();
                }
            }

            public void Dispose()
            {
                if (mppc != null)
                {
                    mppc.Dispose();
                }
            }
        }
    }

    public partial class Generic
    {
        public class Instance
        {
            public int[] BV { get; set; }
            public int[] CV { get; set; }
            public int[] CR { get; set; }
            public bool MSB { get; set; }
            public Block[] Blocks { get; set; }

            public int K
            {
                get
                {
                    return Blocks.Length;
                }
            }

            private double[] _cp;
            public double[] CP
            {
                get
                {
                    if (_cp == null)
                    {
                        _cp = new double[K];
                        double cp = 0;
                        for (int k = 1; k < K; k++)
                        {
                            cp += Blocks[k].P;
                            _cp[k] = cp;
                        }
                    }

                    return _cp;
                }
            }

            public Mat D { get; set; }
            public double[] d { get; set; }

            private double[] fo;
            public double CScale { private set; get; }
#if NetExp_MIPLIB_Lp
            public double ObjectiveConstant { get; set; }
            public bool ExactOraclePoints { get; set; }
#elif NETWORK_SEED
            public double ObjectiveConstant { get; set; }
            public bool ExactOraclePoints { get; set; }
            public int? MasterRandomSeed { get; set; }
#endif
            public double[] f { get; set; }
            public List<int> AV { get; set; }
            public object CInstance { get; set; }
            public string SName { get; set; }
            public string Name { get; set; }
            public double[] CY { get; set; }
            public double[] CO { get; set; }

            public void Reset()
            {
                AV = BV.ToList();
                UpdateObj(1);
            }

            public static Instance ReadFacilityLocationCapData(string file, int K = 1, double sigma_l = 0.1, double sigma_u = 0.3, int scenario_seed = -1)
            {
                return ConvertFromFL(FL.Instance.Read(file, false), K, sigma_l, sigma_u, scenario_seed);
            }

            public static Instance GenerateFLCST(int facilities, int customers, double ratio, string name, Random rnd = null, int K = 1, double sigma_l = 0.1, double sigma_u = 0.3, int scenario_seed = -1)
            {
                return ConvertFromFL(FL.Instance.GenerateCST(facilities, customers, ratio, name, rnd), K, sigma_l, sigma_u, scenario_seed);
            }

            public static Instance ConvertFromFL(FL.Instance fl)
            {
                int n = fl.J.Length, m = fl.I.Length;
                Func<int, int, int> x_linear_index = (j, i) => i + j * m;
                int cnts = n + m + n * m;
                Block block = new Block(n * m, n, cnts);
                block.f = fl.F.ToArray();
                for (int j = 0; j < n; j++)
                {
                    for (int i = 0; i < m; i++)
                    {
                        block.c[x_linear_index(j, i)] = fl.C[j][i];
                    }
                }

                int row = 0;
                for (int j = 0; j < n; j++)
                {
                    block.b[row] = 0;
                    block.B.Add(row, j, fl.S[j]);
                    for (int i = 0; i < m; i++)
                    {
                        block.A.Add(row, x_linear_index(j, i), -fl.D[i]);
                    }

                    row++;
                }

                for (int i = 0; i < m; i++)
                {
                    block.b[row] = 1;
                    for (int j = 0; j < n; j++)
                    {
                        block.A.Add(row, x_linear_index(j, i), 1);
                    }

                    row++;
                }

                for (int j = 0; j < n; j++)
                {
                    for (int i = 0; i < m; i++)
                    {
                        block.b[row] = 0;
                        block.B.Add(row, j, 1);
                        block.A.Add(row, x_linear_index(j, i), -1);
                        row++;
                    }
                }

                block.SliceInfo = Sliced.Info.FromCFLP(fl);
                block.KPInfo = KP.Info.FromCFLP(fl);
                block.P = 1.0;
                Instance instance = new Instance
                {
                    BV = Enumerable.Range(0, n).ToArray(),
                    CV = Enumerable.Range(0, n * m).ToArray(),
                    CR = Enumerable.Range(0, cnts).ToArray(),
                    Blocks = new[]
                    {
                        block
                    },
                    D = new Mat(1, n),
                    d = new[]
                    {
                        fl.D.Sum()
                    },
                    f = fl.F,
                    Name = fl.Name,
                    SName = "CFLP",
                    CInstance = fl
                };
                instance.D.SetRow(0, fl.S);
                instance.Reset();
                return instance;
            }

            public static Instance ConvertFromFL(FL.Instance fl, int K = 1, double sigma_l = 0.1, double sigma_u = 0.3, int seed = -1)
            {
                int n = fl.J.Length, m = fl.I.Length;
                int x_linear_index(int j, int i) => i + j * m;
                int cnts = n + m + n * m;
                Block[] blocks = new Block[K];
                double d_sum = 0;
                double[] nom_d = fl.D.ToArray();
                Random rnd = new Random(seed == -1 ? n * 10000 + m * 1000 + K : seed);
                for (int k = 0; k < K; k++)
                {
                    if (K > 1)
                    {
                        var rnm = rnd.GenerateStandardNormal(m);
                        var sds = new double[m];
                        double sigma;
                        for (int i = 0; i < m; i++)
                        {
                            sigma = sigma_l + (sigma_u - sigma_l) * rnd.NextDouble();
                            sds[i] = Math.Max(0.0, nom_d[i] * (1 + sigma * rnm[i]));
                        }

                        fl.D = sds;
                    }

                    d_sum = Math.Max(d_sum, fl.D.Sum());
                    Block block = new Block(n * m, n, cnts);
                    block.f = fl.F.ToArray();
                    for (int j = 0; j < n; j++)
                    {
                        for (int i = 0; i < m; i++)
                        {
                            block.c[x_linear_index(j, i)] = fl.C[j][i];
                        }
                    }

                    int row = 0;
                    for (int j = 0; j < n; j++)
                    {
                        block.b[row] = 0;
                        block.B.Add(row, j, fl.S[j]);
                        for (int i = 0; i < m; i++)
                        {
                            block.A.Add(row, x_linear_index(j, i), -fl.D[i]);
                        }

                        row++;
                    }

                    for (int i = 0; i < m; i++)
                    {
                        block.b[row] = 1;
                        for (int j = 0; j < n; j++)
                        {
                            block.A.Add(row, x_linear_index(j, i), 1);
                        }

                        row++;
                    }

                    for (int j = 0; j < n; j++)
                    {
                        for (int i = 0; i < m; i++)
                        {
                            block.b[row] = 0;
                            block.B.Add(row, j, 1);
                            block.A.Add(row, x_linear_index(j, i), -1);
                            row++;
                        }
                    }

                    block.SliceInfo = Sliced.Info.FromCFLP(fl);
                    block.KPInfo = KP.Info.FromCFLP(fl);
                    block.P = 1.0 / K;
                    blocks[k] = block;
                }

                Instance instance = new Instance
                {
                    BV = Enumerable.Range(0, n).ToArray(),
                    CV = Enumerable.Range(0, n * m).ToArray(),
                    CR = Enumerable.Range(0, cnts).ToArray(),
                    Blocks = blocks,
                    D = new Mat(1, n),
                    d = new[]
                    {
                        d_sum
                    },
                    f = fl.F,
                    Name = fl.Name,
                    SName = "CFLP",
                    CInstance = fl
                };
                instance.D.SetRow(0, fl.S);
                instance.Reset();
                fl.D = nom_d;
                instance.CY = Enumerable.Repeat(d_sum / fl.S.Sum() + 0.001, instance.BV.Length).ToArray();
                instance.CO = null;
                return instance;
            }

            public static Instance ConvertFromUFL_(FL.Instance fl)
            {
                int n = fl.J.Length, m = fl.I.Length;
                Func<int, int, int> x_linear_index = (j, i) => i + j * m;
                int cnts = m + n * m;
                Block block = new Block(n * m, n, cnts);
                block.f = fl.F.ToArray();
                for (int j = 0; j < n; j++)
                {
                    for (int i = 0; i < m; i++)
                    {
                        block.c[x_linear_index(j, i)] = fl.C[j][i];
                    }
                }

                int row = 0;
                for (int i = 0; i < m; i++)
                {
                    block.b[row] = 1;
                    for (int j = 0; j < n; j++)
                    {
                        block.A.Add(row, x_linear_index(j, i), 1);
                    }

                    row++;
                }

                for (int j = 0; j < n; j++)
                {
                    for (int i = 0; i < m; i++)
                    {
                        block.b[row] = 0;
                        block.B.Add(row, j, 1);
                        block.A.Add(row, x_linear_index(j, i), -1);
                        row++;
                    }
                }

                block.SliceInfo = null;
                block.KPInfo = null;
                block.P = 1.0;
                Instance instance = new Instance
                {
                    BV = Enumerable.Range(0, n).ToArray(),
                    CV = Enumerable.Range(0, n * m).ToArray(),
                    CR = Enumerable.Range(0, cnts).ToArray(),
                    Blocks = new[]
                    {
                        block
                    },
                    D = new Mat(1, n),
                    d = new[]
                    {
                        2.0
                    },
                    f = fl.F,
                    Name = fl.Name,
                    SName = "UFLP",
                    CInstance = fl
                };
                instance.D.SetRow(0, 1);
                instance.Reset();
                instance.CY = Enumerable.Repeat(2.0 / instance.BV.Length + 0.001, instance.BV.Length).ToArray();
                instance.CO = null;
                return instance;
            }

            public static Instance ConvertFromUFL(FL.Instance fl)
            {
                int n = fl.J.Length, m = fl.I.Length, cnts = 1 + n;
                Instance instance = new Instance
                {
                    BV = Enumerable.Range(0, n).ToArray(),
                    CV = Enumerable.Range(0, n).ToArray(),
                    CR = Enumerable.Range(0, cnts).ToArray(),
                    D = new Mat(1, n),
                    d = new[]
                    {
                        2.0
                    },
                    f = fl.F,
                    Blocks = new Block[m],
                    Name = fl.Name,
                    SName = "UFLP",
                    CInstance = fl
                };
                foreach (var k in fl.I)
                {
                    Block block = new Block(n, n, 1 + n);
                    block.f = fl.F.ToArray();
                    for (int j = 0; j < n; j++)
                    {
                        block.c[j] = fl.C[j][k] * m;
                    }

                    int row = 0;
                    block.b[row] = 1;
                    for (int j = 0; j < n; j++)
                        block.A.Add(row, j, 1);
                    row++;
                    for (int j = 0; j < n; j++)
                    {
                        block.b[row] = 0;
                        block.B.Add(row, j, 1);
                        block.A.Add(row, j, -1);
                        row++;
                    }

                    block.SliceInfo = null;
                    // 构造 KPInfo 以启用 knapsack oracle + cut lifting (论文 E.2.2)
                    // block k (客户k) 的子问题: min Σ_j c_j x_j  s.t. Σ x_j >= 1, x_j <= y_j
                    var kpi = new KP.Info
                    {
                        b0 = new double[]
                        {
                            1.0
                        }, // 单个需求约束 Σx_j >= 1
                        SName = "UFLP",
                        Slices = new KP.Slice[n]
                    };
                    for (int j = 0; j < n; j++)
                    {
                        var s = new KP.Slice(new double[] { fl.C[j][k] * m }, // 成本
 new double[] { 1.0 }, // 需求系数
 1.0, // Cap: x_j <= 1*y_j
 1 // 1个需求约束行
                        );
                        s.A0.Add(0, 0, 1); // x_j 参与需求约束
                        kpi.Slices[j] = s;
                    }

                    block.KPInfo = kpi;
                    block.P = 1.0 / m;
                    block.O = fl.J.OrderBy(j => fl.C[j][k]).ToList();
                    instance.Blocks[k] = block;
                }

                instance.D.SetRow(0, 1);
                instance.Reset();
                instance.CY = Enumerable.Repeat(2.0 / instance.BV.Length + 0.001, instance.BV.Length).ToArray();
                instance.CO = null;
                return instance;
            }

            public static Instance ReadND(string file, bool capacitated, int scenarios, bool av, bool ac, double ma)
            {
                FileInfo fi = new FileInfo(file);
                System.IO.StreamReader sr = new System.IO.StreamReader(file);
                sr.ReadLine();
                int[] nums = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(s => int.Parse(s)).ToArray();
                int num_nodes = nums[0];
                int num_arc = nums[1];
                int num_commodities = nums[2];
                var commodities = new List<ND.Commodity>();
                var arcs = new List<ND.Arc>();
                for (int l = 0; l < num_arc; l++)
                {
                    double[] vals = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(s => double.Parse(s)).ToArray();
                    int from = (int)(vals[0] - 1);
                    int to = (int)(vals[1] - 1);
                    double variable_cost = vals[2];
                    double capacity = vals[3];
                    double fixed_cost = vals[4];
                    arcs.Add(new ND.Arc() { From = from, To = to, A = true, E = true, C = capacity, F = fixed_cost, V = variable_cost, Lind = l });
                }

                for (int k = 0; k < num_commodities; k++)
                {
                    double[] vals = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(s => double.Parse(s)).ToArray();
                    commodities.Add(new ND.Commodity() { From = (int)(vals[0] - 1), To = (int)(vals[1] - 1), D = vals[2], I = k });
                }

                Instance instance = capacitated ? GenerateCND(num_nodes, arcs, commodities, scenarios, ma, av, ac, fi.Name) : GenerateUND(num_nodes, arcs, commodities, scenarios, ma, ac, fi.Name);
                return instance;
            }

            public static Instance GenerateCND(int nc, List<ND.Arc> A, List<ND.Commodity> cm, int S, double ma, bool av, bool ac, string name)
            {
                Instance instance = new Instance();
                int n = A.Count, m = cm.Count;
                int rows = nc * m + n;
                if (av)
                    rows += m * n;
                instance.BV = Enumerable.Range(0, n).ToArray();
                instance.CV = Enumerable.Range(0, n * m).ToArray();
                instance.CR = Enumerable.Range(0, rows).ToArray();
                instance.f = A.Select(a => a.F).ToArray();
                double[] nd = cm.Select(i => i.D).ToArray();
                double[][] sds = new double[S][];
                instance.Blocks = new Block[S];
                for (int s = 0; s < S; s++)
                {
                    if (S == 1)
                        sds[s] = nd;
                    else
                    {
                        Random rnd = new Random(s * 1000 + cm.Count * 100 + A.Count * 100 + (int)A.Average(j => j.F / j.C));
                        sds[s] = new double[cm.Count];
                        for (int i = 0; i < cm.Count; i++)
                        {
                            double tr_max = nd[i] * 1.35;
                            double tr_min = 0;
                            double tr_mid = nd[i];
                            double L = tr_mid - 0;
                            double H = tr_max - tr_mid;
                            double R = H + L;
                            double r = rnd.NextDouble();
                            if (r < L / R)
                                sds[s][i] = tr_min + Math.Sqrt(r * L * R);
                            else
                                sds[s][i] = tr_max - Math.Sqrt((1 - r) * H * R);
                        }
                    }

                    double[][] costs = new double[n][];
                    for (int j = 0; j < n; j++)
                        costs[j] = sds[s].Times(A[j].V);
                    Block block = new Block(n * m, n, rows);
                    block.f = instance.f.ToArray();
                    int row = 0;
                    for (int i = 0; i < m; i++)
                    {
                        for (int j = 0; j < n; j++)
                            block.c[j + i * n] = costs[j][i];
                        for (int v = 0; v < nc; v++)
                        {
                            for (int a = 0; a < n; a++)
                            {
                                if (A[a].From == v)
                                    block.A.Add(row, a + i * n, -1);
                                else if (A[a].To == v)
                                    block.A.Add(row, a + i * n, 1);
                            }

                            if (v == cm[i].From)
                                block.b[row] = -1;
                            else if (v == cm[i].To)
                                block.b[row] = 1;
                            row++;
                        }
                    }

                    for (int j = 0; j < n; j++)
                    {
                        for (int i = 0; i < m; i++)
                        {
                            block.A.Add(row, j + i * n, -sds[s][i]);
                        }

                        block.B.Add(row, j, A[j].C);
                        block.b[row] = 0;
                        row++;
                        if (av)
                        {
                            for (int i = 0; i < m; i++)
                            {
                                block.A.Add(row, j + i * n, -1);
                                block.B.Add(row, j, 1);
                                block.b[row] = 0;
                                row++;
                            }
                        }
                    }

                    block.SliceInfo = Sliced.Info.FromNDP(nc, A, cm, sds[s], costs, -1, true, av);
                    block.KPInfo = KP.Info.FromNDP(nc, A, cm, sds[s], costs);
                    block.P = 1.0 / S;
                    instance.Blocks[s] = block;
                }

                if (ac)
                {
                    List<int>[] ics = new List<int>[nc], ocs = new List<int>[nc];
                    List<int>[] ias = new List<int>[nc], oas = new List<int>[nc];
                    for (int i = 0; i < m; i++)
                    {
                        int v = cm[i].To;
                        if (ics[v] == null)
                            ics[v] = new List<int>
                            {
                                i
                            };
                        else
                            ics[v].Add(i);
                        v = cm[i].From;
                        if (ocs[v] == null)
                            ocs[v] = new List<int>
                            {
                                i
                            };
                        else
                            ocs[v].Add(i);
                    }

                    for (int j = 0; j < n; j++)
                    {
                        int v = A[j].To;
                        if (ias[v] == null)
                            ias[v] = new List<int>()
                            {
                                j
                            };
                        else
                            ias[v].Add(j);
                        v = A[j].From;
                        if (oas[v] == null)
                            oas[v] = new List<int>()
                            {
                                j
                            };
                        else
                            oas[v].Add(j);
                    }

                    instance.D = new Mat(ics.Count(_ => _ != null) + ocs.Count(_ => _ != null), n);
                    instance.d = Enumerable.Repeat(1.0, instance.D.RowCount).ToArray();
                    int row = 0;
                    foreach (bool incoming in new[]
                    {
                        true,
                        false
                    }

                    )
                    {
                        var node_commodities = incoming ? ics : ocs;
                        var node_arcs = incoming ? ias : oas;
                        for (int v = 0; v < nc; v++)
                        {
                            if (node_commodities[v] == null)
                                continue;
                            foreach (var j in node_arcs[v])
                                instance.D.Add(row, j, 1);
                            var cap_sorted_arcs = node_arcs[v].OrderByDescending(j => A[j].C).ToList();
                            int h = 0;
                            double satisfied_demand = 0;
                            double max_required_demand = 0;
                            for (int s = 0; s < s; s++)
                            {
                                double required_demand = node_commodities[v].Sum(i => sds[s][i]);
                                if (required_demand > max_required_demand)
                                    max_required_demand = required_demand;
                            }

                            while (satisfied_demand < max_required_demand)
                            {
                                if (h >= cap_sorted_arcs.Count)
                                    return null;
                                satisfied_demand += A[cap_sorted_arcs[h]].C;
                                h++;
                            }

                            instance.d[row] = Math.Min(h + 1, cap_sorted_arcs.Count);
                            row++;
                        }
                    }
                }
                else
                {
                    instance.D = new Mat(1, n);
                    instance.D.SetRow(0, Enumerable.Repeat(1.0, n).ToArray());
                    instance.d = new[]
                    {
                        ma
                    };
                }

                instance.Reset();
                instance.Name = name;
                instance.SName = "CNDP";
                double eps = 1e-1;
                instance.CY = Generic.ProduceCKP(instance, true, eps, out double[] obj_vals);
                if (instance.CY == null && eps > 0)
                    instance.CY = Generic.ProduceCKP(instance, true, 0, out obj_vals);
                if (instance.CY != null)
                {
                    foreach (int j in instance.BV)
                        if (instance.CY[j] < eps)
                            instance.CY[j] = eps;
                    instance.CO = obj_vals;
                }

                return instance;
            }

            public static Instance GenerateUND(int nc, List<ND.Arc> A, List<ND.Commodity> cm, int S, double ma, bool ac, string name)
            {
                int n = A.Count, m = cm.Count;
                double[] f = A.Select(a => a.F).ToArray();
                Instance instance = new Instance();
                int tb = m * S;
                instance.Blocks = new Block[tb];
                double[] nd = cm.Select(i => i.D).ToArray();
                double[][] sds = new double[S][];
                int row = 0;
                for (int s = 0; s < S; s++)
                {
                    if (S == 1)
                        sds[s] = nd;
                    else
                    {
                        Random rnd = new Random(s * 1000 + cm.Count * 100 + A.Count * 100 + (int)(A.Average(j => j.F / j.C)));
                        sds[s] = new double[cm.Count];
                        for (int i = 0; i < cm.Count; i++)
                        {
                            double tr_max = nd[i] * 1.35;
                            double tr_min = 0;
                            double tr_mid = nd[i];
                            double L = tr_mid - 0;
                            double H = tr_max - tr_mid;
                            double R = H + L;
                            double r = rnd.NextDouble();
                            if (r < L / R)
                                sds[s][i] = tr_min + Math.Sqrt(r * L * R);
                            else
                                sds[s][i] = tr_max - Math.Sqrt((1 - r) * H * R);
                        }
                    }

                    double[][] C = new double[n][];
                    for (int j = 0; j < n; j++)
                        C[j] = sds[s].Times(A[j].V * m);
                    for (int i = 0; i < m; i++)
                    {
                        Block block = new Block(n, n, nc + n);
                        block.c = A.Select(a => C[a.Lind][i]).ToArray();
                        block.f = f.ToArray();
                        row = 0;
                        for (int v = 0; v < nc; v++)
                        {
                            for (int j = 0; j < n; j++)
                            {
                                if (A[j].From == v)
                                    block.A.Add(row, j, -1);
                                else if (A[j].To == v)
                                    block.A.Add(row, j, 1);
                            }

                            if (v == cm[i].From)
                                block.b[row] = -1;
                            else if (v == cm[i].To)
                                block.b[row] = 1;
                            row++;
                        }

                        for (int j = 0; j < n; j++)
                        {
                            block.A.Add(row, j, -1);
                            block.B.Add(row, j, 1);
                            block.b[row] = 0;
                            row++;
                        }

                        block.SliceInfo = Sliced.Info.FromNDP(nc, A, cm, sds[s], C, i, false, false);
                        block.KPInfo = null;
                        block.P = 1.0 / tb;
                        instance.Blocks[s * m + i] = block;
                    }
                }

                instance.BV = Enumerable.Range(0, n).ToArray();
                instance.CV = Enumerable.Range(0, n).ToArray();
                instance.CR = Enumerable.Range(0, n + nc).ToArray();
                instance.f = f;
                if (ac)
                {
                    List<int>[] ics = new List<int>[nc], ocs = new List<int>[nc];
                    List<int>[] ias = new List<int>[nc], oas = new List<int>[nc];
                    for (int i = 0; i < m; i++)
                    {
                        int v = cm[i].To;
                        if (ics[v] == null)
                            ics[v] = new List<int>
                            {
                                i
                            };
                        else
                            ics[v].Add(i);
                        v = cm[i].From;
                        if (ocs[v] == null)
                            ocs[v] = new List<int>
                            {
                                i
                            };
                        else
                            ocs[v].Add(i);
                    }

                    for (int j = 0; j < n; j++)
                    {
                        int v = A[j].To;
                        if (ias[v] == null)
                            ias[v] = new List<int>()
                            {
                                j
                            };
                        else
                            ias[v].Add(j);
                        v = A[j].From;
                        if (oas[v] == null)
                            oas[v] = new List<int>()
                            {
                                j
                            };
                        else
                            oas[v].Add(j);
                    }

                    instance.D = new Mat(ics.Count(_ => _ != null) + ocs.Count(_ => _ != null), n);
                    instance.d = Enumerable.Repeat(1.0, instance.D.RowCount).ToArray();
                    row = 0;
                    foreach (bool incoming in new[]
                    {
                        true,
                        false
                    }

                    )
                    {
                        var node_commodities = incoming ? ics : ocs;
                        var node_arcs = incoming ? ias : oas;
                        for (int v = 0; v < nc; v++)
                        {
                            if (node_commodities[v] == null)
                                continue;
                            foreach (var j in node_arcs[v])
                                instance.D.Add(row, j, 1);
                            int h = 0;
                            if (node_arcs[v].Count == 0)
                                return null;
                            instance.d[row] = Math.Min(h + 1, node_arcs[v].Count);
                            row++;
                        }
                    }
                }
                else
                {
                    instance.D = new Mat(1, n);
                    instance.D.SetRow(0, Enumerable.Repeat(1.0, n).ToArray());
                    instance.d = new[]
                    {
                        ma
                    };
                }

                instance.Reset();
                instance.Name = name;
                instance.SName = "UNDP";
                return instance;
            }

            public static Instance ReadSNI(string base_dir, int instanceNo, int snipno, double budget, string name)
            {
                string intd_arc = string.Format(@"{0}\intd_arc{1}.txt", base_dir, instanceNo);
                string arcgain = string.Format(@"{0}\arcgain{1}.txt", base_dir, instanceNo);
                string scenarios = string.Format(@"{0}\Scenarios.txt", base_dir);
                string psi = string.Format(@"{0}\psi.txt", base_dir);
                List<SNI.Arc> D = new List<SNI.Arc>();
                List<SNI.Arc> A_minus_D = new List<SNI.Arc>();
                List<SNI.Arc> S = new List<SNI.Arc>();
                SNI.Node[] all_nodes = new SNI.Node[1000];
                StreamReader sr = null;
                string l = null;
                for (int af = 0; af < 3; af++)
                {
                    string file = af == 0 ? intd_arc : af == 1 ? arcgain : scenarios;
                    if (!File.Exists(file))
                        continue;
                    sr = new StreamReader(file);
                    while ((l = sr.ReadLine()) != null)
                    {
                        if (l == "")
                            continue;
                        var vals = l.Split(new[] { '\t' }, StringSplitOptions.RemoveEmptyEntries);
                        int i = int.Parse(vals[0]);
                        int j = int.Parse(vals[1]);
                        foreach (var v in new[]
                        {
                            i,
                            j
                        }

                        )
                        {
                            if (all_nodes[v] == null)
                                all_nodes[v] = new SNI.Node
                                {
                                    Index = v
                                };
                        }

                        double r = double.Parse(vals[2]);
                        double q = 0;
                        if (af == 0)
                        {
                            if (snipno == 2)
                                q = r * 0.5;
                            else if (snipno == 3)
                                q = r * 0.1;
                            else if (snipno == 4)
                                q = 0;
                            else
                                q = double.Parse(vals[3]);
                        }

                        SNI.Arc a = new SNI.Arc
                        {
                            From = all_nodes[i],
                            To = all_nodes[j],
                            q = q,
                            r = r
                        };
                        if (af == 0)
                            D.Add(a);
                        else if (af == 1)
                            A_minus_D.Add(a);
                        else
                            S.Add(a);
                    }

                    sr.Close();
                }

                var nodes = all_nodes.Where(_ => _ != null).ToList();
                for (int v = 0; v < nodes.Count; v++)
                    nodes[v].Index = v;
                sr = new StreamReader(psi);
                var all_lines = sr.ReadToEnd().Replace('\n', ' ');
                sr.Close();
                List<double[]> psi_vals = all_lines.Split(new[] { "], [" }, StringSplitOptions.RemoveEmptyEntries).Select(r => r.Trim('[', ']').Split(',').Select(c => double.Parse(c)).ToArray()).ToList();
                Instance snip = new Instance();
                int n = D.Count, m = nodes.Count;
                int rows = 1 + A_minus_D.Count + D.Count + D.Count(_ => _.q > 0);
                snip.BV = Enumerable.Range(0, n).ToArray();
                snip.CV = Enumerable.Range(0, m).ToArray();
                snip.CR = Enumerable.Range(0, rows).ToArray();
                snip.f = null;
                snip.Blocks = new Block[S.Count];
                for (int k = 0; k < S.Count; k++)
                {
                    var s = S[k];
                    Block block = new Block(m, n, rows);
                    block.f = snip == null || snip.f == null ? null : snip.f.ToArray();
                    block.c[s.From.Index] = 1;
                    int row = 0;
                    block.A.Add(row, s.To.Index, 1);
                    block.b[row] = 1;
                    row++;
                    foreach (var a in A_minus_D)
                    {
                        block.A.Add(row, a.From.Index, 1);
                        block.A.Add(row, a.To.Index, -a.r);
                        row++;
                    }

                    foreach (var j in snip.BV)
                    {
                        var a = D[j];
                        block.A.Add(row, a.From.Index, 1);
                        block.A.Add(row, a.To.Index, -a.r);
                        block.B.Add(row, j, (a.r - a.q) * psi_vals[k][a.To.Index]);
                        row++;
                    }

                    foreach (var a in D.Where(a => a.q > 0))
                    {
                        block.A.Add(row, a.From.Index, 1);
                        block.A.Add(row, a.To.Index, -a.q);
                        row++;
                    }

                    block.P = s.r;
                    snip.Blocks[k] = block;
                }

                snip.D = new Mat(1, n);
                snip.D.SetRow(0, Enumerable.Repeat(-1.0, n).ToArray());
                snip.d = new[]
                {
                    -budget
                };
                snip.Reset();
                snip.Name = name != "" ? name : string.Format("I{0};S{1};B{2}", instanceNo, snipno, budget);
                snip.SName = "SNIP";
                Console.WriteLine("Loaded {0}", snip.Name);
                return snip;
            }

            internal void UpdateObj(double scale)
            {
                if (CScale == 0)
                    fo = f == null ? null : f.ToArray();
                CScale = scale;
                f = fo == null ? null : fo.Times(1 / scale);
                for (int k = 0; k < K; k++)
                    Blocks[k].UpdateObj(scale);
            }
        }

        public class Block
        {
            private double[] fo;
            private double[] co;
            private double cscale;
            public double[] c { get; set; }
            public double[] f { get; set; }
            public Mat A { get; set; }
            public Mat B { get; set; }
            public double[] b { get; set; }
            public double w { get; set; }
            public Sliced.Info SliceInfo { get; set; }
            public KP.Info KPInfo { get; set; }
            public double P { get; set; }
            public List<int> O { get; set; }

            public Block(int c_var_count, int b_var_count, int row_count)
            {
                c = new double[c_var_count];
                f = new double[b_var_count];
                b = new double[row_count];
                B = new Mat(row_count, b_var_count);
                A = new Mat(row_count, c_var_count);
            }

            public void UpdateObj(double scale)
            {
                if (cscale == 0)
                {
                    fo = f == null ? null : f.ToArray();
                    co = c.ToArray();
                }

                cscale = scale;
                f = fo == null ? null : fo.Times(1 / scale);
                c = co.Times(1 / scale);
                if (SliceInfo != null)
                    SliceInfo.UpdateObj(scale);
                if (KPInfo != null)
                    KPInfo.UpdateObj(scale);
            }
        }

        public partial class Benders : IDisposable
        {
            public Instance Instance { get; set; }
            public ParameterSet Parameters { get; set; }

            Master master_milp = null;
            Master master_test1_lp = null;
            Master master_test2_milp = null;
            List<Master> masters = null;
            List<int>[] reduction_sets;
            List<int> unified_reduction_set;
            bool unified_set = true;
            public static Benders Initialize(Instance Instance, ParameterSet Parameters)
            {
                Instance.Reset();
                Benders bd = new Benders()
                {
                    Instance = Instance,
                    Parameters = Parameters
                };
                bd.masters = new List<Master>();
                bd.master_milp = Master.Setup(Instance, false);
                bd.masters.Add(bd.master_milp);
                return bd;
            }

            public static SSol SolveSLP(Cplx cplex, Instance instance, int k, double[] y)
            {
                INumVar[] u = cplex.NumVarArray(instance.CR.Length, 0, double.MaxValue);
                IRange[] x_cnts = new IRange[instance.CV.Length];
                ILinearNumExpr obj = cplex.LinearNumExpr();
                foreach (int i in instance.CR)
                {
                    double coef = instance.Blocks[k].b[i];
                    if (instance.Blocks[k].B.Rows[i] != null)
                    {
                        var row = instance.Blocks[k].B.Rows[i];
                        for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                        {
                            int j = row.NonZeroEntries[_j];
                            double v = row.Values[_j];
                            coef -= v * y[j];
                        }
                    }

                    obj.AddTerm(u[i], coef);
                }

                foreach (int l in instance.CV)
                {
                    ILinearNumExpr cnt = cplex.LinearNumExpr();
                    if (instance.Blocks[k].A.Columns[l] != null)
                    {
                        var col = instance.Blocks[k].A.Columns[l];
                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                        {
                            int i = col.NonZeroEntries[_i];
                            double v = col.Values[_i];
                            cnt.AddTerm(u[i], v);
                        }
                    }

                    x_cnts[l] = cplex.AddLe(cnt, instance.Blocks[k].c[l]);
                }

                cplex.AddMaximize(obj);
                SSol solution = null;
                double start = cplex.GetTime();
                if (cplex.Solve())
                {
                    solution = new SSol();
                    solution.ObjValue = cplex.ObjValue;
                    solution.YObjValue = cplex.ObjValue;
                    solution.Time = cplex.GetTime() - start;
                    solution.Pi = cplex.GetValues(u);
                    solution.X = cplex.GetDuals(x_cnts);
                    solution.Pi0 = 1;
                }
                else
                {
                }

                return solution;
            }

            public static SSol SolvePLP(Cplx cplex, Instance instance, int k, double[] y)
            {
                INumVar[] x = cplex.NumVarArray(instance.CV.Length, 0, 1e+10);
                IRange[] cnts = new IRange[instance.CR.Length];
                foreach (int i in instance.CR)
                {
                    double rhs = instance.Blocks[k].b[i];
                    if (instance.Blocks[k].B.Rows[i] != null)
                    {
                        var row = instance.Blocks[k].B.Rows[i];
                        for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                        {
                            int j = row.NonZeroEntries[_j];
                            double v = row.Values[_j];
                            rhs -= v * y[j];
                        }
                    }

                    ILinearNumExpr cnt = cplex.LinearNumExpr();
                    if (instance.Blocks[k].A.Rows[i] != null)
                    {
                        var row = instance.Blocks[k].A.Rows[i];
                        for (int _l = 0; _l < row.NonZeroEntries.Count; _l++)
                        {
                            int l = row.NonZeroEntries[_l];
                            double v = row.Values[_l];
                            cnt.AddTerm(v, x[l]);
                        }
                    }

                    cnts[i] = cplex.AddGe(cnt, rhs);
                }

                cplex.AddMinimize(cplex.ScalProd(x, instance.Blocks[k].c));
                SSol solution = null;
                double start = cplex.GetTime();
                if (cplex.Solve())
                {
                    solution = new SSol();
                    solution.ObjValue = cplex.ObjValue;
                    solution.YObjValue = cplex.ObjValue;
                    solution.Time = cplex.GetTime() - start;
                    solution.X = cplex.GetValues(x);
                    solution.Pi = cplex.GetDuals(cnts);
                    solution.Pi0 = 1;
                }
                else
                {
                }

                return solution;
            }

            public static void GetYRanges(Instance instance, SSol[] sub_sols, out double[] y_u, out double[] y_l)
            {
                y_u = new double[instance.BV.Length];
                y_l = new double[instance.BV.Length];
                foreach (int j in instance.BV)
                {
                    y_u[j] = double.MaxValue;
                    y_l[j] = double.MinValue;
                }

                for (int k = 0; k < instance.K; k++)
                {
                    double[] b_Bx = instance.Blocks[k].b.ToArray();
                    foreach (int i in instance.CR)
                    {
                        var row = instance.Blocks[k].A.Rows[i];
                        if (row != null)
                        {
                            for (int ll = 0; ll < row.Values.Count; ll++)
                            {
                                double v = row.Values[ll];
                                int l = row.NonZeroEntries[ll];
                                b_Bx[i] -= sub_sols[k].X[l] * v;
                            }
                        }
                    }

                    foreach (int j in instance.BV)
                    {
                        var col = instance.Blocks[k].B.Columns[j];
                        if (col != null)
                        {
                            for (int ii = 0; ii < col.Values.Count; ii++)
                            {
                                double v = col.Values[ii];
                                int i = col.NonZeroEntries[ii];
                                if (v > 0 && y_l[j] < b_Bx[i] / v)
                                    y_l[j] = b_Bx[i] / v;
                                else if (v < 0 && y_u[j] > -b_Bx[i] / v)
                                    y_u[j] = -b_Bx[i] / v;
                            }
                        }
                    }
                }
            }

            public static void SolveProjection(double[] f, double q, double[] y_l, double[] y_u, double[] y_t, double ecx, out double obj_val, out double theta, out double[] y)
            {
                int N = f.Length;
                Func<int, double, double> solve_yj = (j, t) =>
                {
                    double yh;
                    if (f[j] * t <= 0)
                        yh = y_t[j];
                    else
                    {
                        if (q > 1)
                        {
                            yh = y_t[j] - Math.Pow(t * f[j] / q, 1 / (q - 1));
                        }
                        else if (q == 1)
                        {
                            if (-1 + t * f[j] >= 0)
                                yh = y_t[j];
                            else
                                yh = double.MinValue;
                        }
                        else
                        {
                            throw new System.ArgumentException("Invalid q<1");
                        }
                    }

                    if (yh < y_l[j])
                        return y_l[j];
                    if (yh > y_u[j])
                        return y_u[j];
                    return yh;
                };
                double theta_l = 0;
                double theta_r = double.MaxValue;
                double slope_l = double.MaxValue;
                double slope_r = double.MinValue;
                double obj_l = double.MinValue;
                double obj_r = double.MinValue;
                y = new double[N];
                obj_val = double.MinValue;
                theta = 0;
                double th = theta_l;
                for (int j = 0; j < N; j++)
                {
                    if (f[j] > 0 && th < 1 / f[j])
                        th = 1 / f[j];
                }

                int iteration = 0;
                while (true)
                {
                    double slope = -ecx;
                    double obj_th = 0;
                    double[] y_th = new double[N];
                    for (int j = 0; j < N; j++)
                    {
                        y_th[j] = solve_yj(j, th);
                        slope += f[j] * y_th[j];
                        obj_th += Math.Pow(Math.Abs(y_th[j] - y_t[j]), q);
                    }

                    if (q > 1)
                        obj_th = Math.Pow(obj_th, 1 / q);
                    obj_th += slope * th;
                    if (obj_th > obj_val)
                    {
                        obj_val = obj_th;
                        y = y_th;
                        theta = th;
                    }

                    if (slope > 0)
                    {
                        slope_l = slope;
                        theta_l = th;
                        obj_l = obj_th;
                    }
                    else
                    {
                        slope_r = slope;
                        theta_r = th;
                        obj_r = obj_th;
                    }

                    double th_corner;
                    double ub = double.MaxValue;
                    if (theta_r == double.MaxValue)
                    {
                        th_corner = 2 * th + 0.1;
                    }
                    else
                    {
                        if (slope < 0 && slope_l == double.MaxValue)
                        {
                            th_corner = theta_l;
                        }
                        else
                        {
                            th_corner = ((obj_r - slope_r * theta_r) - (obj_l - slope_l * theta_l)) / (slope_r - slope_l);
                        }

                        ub = obj_th + slope * (th_corner - th);
                    }

                    if (Math.Abs(th - th_corner) < 1e-8 || Math.Abs(slope) < 1e-8 || (obj_val > 0 && (ub - obj_val) / obj_val < 1e-1))
                        break;
                    th = th_corner;
                    iteration++;
                }
            }

            public void Dispose()
            {
                if (master_milp != null)
                    master_milp.Dispose();
                if (master_test1_lp != null)
                    master_test1_lp.Dispose();
                if (master_test2_milp != null)
                    master_test2_milp.Dispose();
            }

            public class Pi0SS
            {
                public SSol Sub { get; set; }
                public double[] Y { get; set; }
                public double Pi0 { get; set; }
            }

            public class SSSol
            {
                public CInf Cut { get; set; }
                public double[] Y { get; set; }
                public double ObjValue { get; set; }
                public double RightHandScale { get; set; } = 1.0;
            }

            public class SSol
            {
                public double[] Pi { get; set; }
                public double[] X { get; set; }
                public double Pi0 { get; set; }
                public double[] Tau { get; set; }
                public double Pi0SP { get; set; }
                public double[] Pi0AR { get; set; }
                public double ObjValue { get; set; }
                public double YObjValue { get; set; }
                public double Time { get; set; }

                private void ToCInf(Instance instance, int k, out double rhs, out double[] y, out double e, bool include_f = false)
                {
                    rhs = instance.CR.Sum(i => this.Pi[i] * instance.Blocks[k].b[i]);
                    e = Pi0 > 0 ? 1 : 0;
                    if (Tau != null)
                    {
                        y = Tau.ToArray();
                        if (!include_f && instance.Blocks[k].f != null)
                            foreach (int j in instance.AV)
                                y[j] += instance.Blocks[k].f[j] * Pi0;
                    }
                    else
                    {
                        if (include_f && instance.Blocks[k].f != null)
                            y = instance.Blocks[k].f.Times(-Pi0);
                        else
                            y = new double[instance.BV.Length];
                        foreach (int j in instance.AV)
                        {
                            if (instance.Blocks[k].B.Columns[j] != null)
                            {
                                var col = instance.Blocks[k].B.Columns[j];
                                for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                                {
                                    int i = col.NonZeroEntries[_i];
                                    double v = col.Values[_i];
                                    y[j] += Pi[i] * v;
                                }
                            }
                        }
                    }

                    if (Pi0 > 0)
                    {
                        e = 1;
                        rhs /= Pi0;
                        foreach (int j in instance.AV)
                            y[j] /= Pi0;
                    }
                }

                public CInf ToCInf(Instance instance, int k, bool include_f = false)
                {
                    ToCInf(instance, k, out double rhs, out double[] y, out double e, include_f);
                    return new CInf(e, y, rhs, include_f);
                }
            }

            public class Master : IDisposable
            {
                public Cplx Cplex { get; set; }
                public INumVar[] E { get; set; }
                public INumVar[] Y { get; set; }

                private Instance Instance;
                private List<IRange> Cuts { get; set; }

                public static Master Setup(Instance Instance, bool relax)
                {
                    Master mp = new Master
                    {
                        Cuts = new List<IRange>(),
                        Instance = Instance,
                        Cplex = new Cplx()
                    };
                    mp.Y = mp.Cplex.NumVarArray(Instance.BV.Length, 0, 1, relax ? NumVarType.Float : NumVarType.Bool);
                    mp.E = mp.Cplex.NumVarArray(Instance.K, 0, double.MaxValue);
                    ILinearNumExpr obj = mp.Cplex.LinearNumExpr();
                    for (int k = 0; k < Instance.K; k++)
                    {
                        obj.AddTerm(1, mp.E[k]);
                    }

                    if (Instance.f != null)
                        obj.AddTerms(Instance.f, mp.Y);
                    if (Instance.D != null)
                    {
                        for (int i = 0; i < Instance.D.RowCount; i++)
                        {
                            ILinearNumExpr expr = mp.Cplex.LinearNumExpr();
                            for (int _j = 0; _j < Instance.D.Rows[i].NonZeroEntries.Count; _j++)
                            {
                                int j = Instance.D.Rows[i].NonZeroEntries[_j];
                                double v = Instance.D.Rows[i].Values[_j];
                                expr.AddTerm(mp.Y[j], v);
                            }

                            mp.Cplex.AddGe(expr, Instance.d[i]);
                        }
                    }

                    mp.Cplex.AddMinimize(obj);
                    return mp;
                }

                public void AddCut(int k, double rhs, double[] y, double e = 1)
                {
                    ILinearNumExpr cut = this.Cplex.LinearNumExpr();
                    cut.AddTerm(e, this.E[k]);
                    cut.AddTerms(y, Y);
                    IRange constraint = this.Cplex.AddGe(cut, rhs);
                    Cuts.Add(constraint);
                }

                public void AddCut(int k, CInf ci)
                {
                    ILinearNumExpr cut = this.Cplex.LinearNumExpr();
                    cut.AddTerm(ci.E, this.E[k]);
                    cut.AddTerms(ci.Y, Y);
                    IRange constraint = this.Cplex.AddGe(cut, ci.RHS);
                    Cuts.Add(constraint);
                }

                public void AddCut(CInf[] cis, ST st, double th)
                {
                    ILinearNumExpr cut = this.Cplex.LinearNumExpr();
                    double rhs = 0;
                    int terms_added = 0;
                    for (int k = 0; k < Instance.K; k++)
                    {
                        var ci = cis[k];
                        if (ci == null)
                            continue;
                        if (Math.Abs(ci.E) < th || st == ST.Multi)
                        {
                            AddCut(k, ci);
                        }
                        else
                        {
                            terms_added++;
                            rhs += ci.RHS;
                            cut.AddTerm(ci.E, E[k]);
                            cut.AddTerms(ci.Y, Y);
                        }
                    }

                    if (terms_added > 0)
                    {
                        IRange constraint = this.Cplex.AddGe(cut, rhs);
                        Cuts.Add(constraint);
                    }
                }

                public void Solve(out double[] y, out double[] e, out double obj, out double time)
                {
                    double start = this.Cplex.GetTime();
                    if (this.Cplex.Solve())
                    {
                        y = new double[this.Y.Length];
                        foreach (int j in Instance.AV)
                        {
                            y[j] = (int)(this.Cplex.GetValue(this.Y[j]) + 0.5);
                        }

                        e = this.Cplex.GetValues(this.E);
                        obj = this.Cplex.ObjValue;
                        time = this.Cplex.GetTime() - start;
                    }
                    else
                    {
                        y = null;
                        e = null;
                        obj = time = -1;
                    }
                }

                public void SolveLP(out double[] y, out double[] rcs, out List<int> nb, out double[] dvs, out double[] e, out double obj_v, out double time)
                {
                    dvs = null;
                    double start = this.Cplex.GetTime();
                    if (this.Cplex.Solve())
                    {
                        y = new double[this.Y.Length];
                        rcs = new double[this.Y.Length];
                        nb = new List<int>();
                        foreach (int j in Instance.AV)
                        {
                            y[j] = this.Cplex.GetValue(this.Y[j]);
                            rcs[j] = this.Cplex.GetReducedCost(this.Y[j]);
                            var basis_status = Cplex.GetBasisStatus(this.Y[j]);
                            if (basis_status != ILOG.CPLEX.Cplex.BasisStatus.Basic)
                            {
                                nb.Add(j);
                            }
                        }

                        e = this.Cplex.GetValues(this.E);
                        obj_v = this.Cplex.ObjValue;
                        time = this.Cplex.GetTime() - start;
                        dvs = Cplex.GetDuals(Cuts.ToArray());
                    }
                    else
                    {
                        y = null;
                        rcs = null;
                        nb = null;
                        e = null;
                        obj_v = time = -1;
                    }
                }

                public void Dispose()
                {
                    if (Cplex != null)
                        Cplex.Clear();
                }
            }

            public class CFLP_DSP : IDisposable
            {
                Cplx cplex;
                INumVar[] alpha;
                INumVar[] beta;
                INumVar[][] nu;
                IObjective objective;
                FL.Instance cflp;
                public double[] ly;
                public CFLP_DSP(FL.Instance cflp, Cplx cplex, bool light)
                {
                    this.cflp = cflp;
                    this.cplex = cplex;
                    alpha = cplex.NumVarArray(cflp.I.Length, 0, double.MaxValue);
                    beta = cplex.NumVarArray(cflp.J.Length, 0, double.MaxValue);
                    nu = null;
                    ILinearNumExpr obj = cplex.LinearNumExpr();
                    if (!light)
                    {
                        nu = new INumVar[cflp.J.Length][];
                        for (int j = 0; j < cflp.J.Length; j++)
                        {
                            nu[j] = cplex.NumVarArray(cflp.I.Length, 0, double.MaxValue);
                        }
                    }

                    foreach (int i in cflp.I)
                    {
                        obj.AddTerm(1, alpha[i]);
                        for (int j = 0; j < cflp.J.Length; j++)
                        {
                            ILinearNumExpr cnt = cplex.LinearNumExpr();
                            cnt.AddTerm(1, alpha[i]);
                            cnt.AddTerm(-cflp.D[i], beta[j]);
                            if (!light)
                                cnt.AddTerm(-1, nu[j][i]);
                            cplex.AddLe(cnt, cflp.C[j][i]);
                        }
                    }

                    objective = cplex.AddMaximize(obj);
                    ly = new double[cflp.J.Length];
                }

                public void Separate(double[] y, out double obj_value, out double time, out double[] alpha_v, out double[] be, out double[][] nu_v)
                {
                    foreach (int j in cflp.J)
                    {
                        if (ly[j] != y[j])
                        {
                            cplex.SetLinearCoef(objective, beta[j], -cflp.S[j] * y[j]);
                            if (nu != null)
                                foreach (int i in cflp.I)
                                {
                                    cplex.SetLinearCoef(objective, nu[j][i], -y[j]);
                                }

                            ly[j] = y[j];
                        }
                    }

                    double start = cplex.GetTime();
                    if (cplex.Solve())
                    {
                        time = cplex.GetTime() - start;
                        obj_value = cplex.ObjValue;
                        alpha_v = cplex.GetValues(alpha);
                        be = cplex.GetValues(beta);
                        nu_v = null;
                        if (nu != null)
                        {
                            nu_v = new double[cflp.J.Length][];
                            foreach (int j in cflp.J)
                            {
                                nu_v[j] = cplex.GetValues(nu[j]);
                            }
                        }
                    }
                    else
                    {
                        time = obj_value = -1;
                        alpha_v = null;
                        be = null;
                        nu_v = null;
                    }
                }

                public void Dispose()
                {
                    if (cplex != null)
                        cplex.Clear();
                }
            }

            public class CFLP_PSP : IDisposable
            {
                Cplx cplex;
                INumVar[][] x;
                INumVar[] q;
                IRange[] sr, dr;
                IObjective objective;
                bool yb;
                FL.Instance cflp;
                public double[] ly;
                public CFLP_PSP(FL.Instance cflp, Cplx cplex, bool yb)
                {
                    this.cflp = cflp;
                    this.cplex = cplex;
                    this.yb = yb;
                    int n = cflp.J.Length;
                    int m = cflp.I.Length;
                    this.ly = new double[n];
                    x = new INumVar[n][];
                    for (int j = 0; j < n; j++)
                    {
                        x[j] = cplex.NumVarArray(m, 0, yb ? ly[j] : double.MaxValue);
                    }

                    if (!yb)
                        q = cplex.NumVarArray(n, double.MinValue, double.MaxValue);
                    ILinearNumExpr obj = cplex.LinearNumExpr();
                    for (int j = 0; j < n; j++)
                    {
                        obj.AddTerms(cflp.C[j], x[j]);
                    }

                    objective = cplex.AddMinimize(obj);
                    dr = new IRange[m];
                    for (int i = 0; i < m; i++)
                    {
                        ILinearNumExpr x_i = cplex.LinearNumExpr();
                        for (int j = 0; j < n; j++)
                        {
                            x_i.AddTerm(1, x[j][i]);
                            if (!yb)
                                cplex.AddLe(x[j][i], q[j]);
                        }

                        dr[i] = cplex.AddEq(x_i, 1);
                    }

                    sr = new IRange[n];
                    for (int j = 0; j < n; j++)
                    {
                        var sup_j = cplex.LinearNumExpr();
                        sup_j.AddTerms(cflp.D, x[j]);
                        if (!yb)
                        {
                            sup_j.AddTerm(-cflp.S[j], q[j]);
                            sr[j] = cplex.AddLe(sup_j, 0);
                        }
                        else
                        {
                            sr[j] = cplex.AddLe(sup_j, ly[j] * cflp.S[j]);
                        }
                    }
                }

                public void Separate(double[] y, out double obj_value, out double time, out double[] alpha, out double[] rc)
                {
                    if (yb)
                    {
                        foreach (int j in cflp.J)
                        {
                            if (ly[j] != y[j])
                            {
                                sr[j].UB = y[j] * cflp.S[j];
                                foreach (int i in cflp.I)
                                {
                                    x[j][i].UB = y[j];
                                }
                            }
                        }
                    }
                    else
                    {
                        foreach (int j in cflp.J)
                        {
                            if (ly[j] != y[j])
                            {
                                q[j].LB = q[j].UB = y[j];
                                ly[j] = y[j];
                            }
                        }
                    }

                    double start = cplex.GetTime();
                    if (cplex.Solve())
                    {
                        time = cplex.GetTime() - start;
                        obj_value = cplex.ObjValue;
                        alpha = cplex.GetDuals(dr);
                        if (!yb)
                            rc = cplex.GetReducedCosts(q);
                        else
                            rc = null;
                    }
                    else
                    {
                        time = obj_value = -1;
                        alpha = null;
                        rc = null;
                    }
                }

                public void Dispose()
                {
                    if (cplex != null)
                        cplex.Clear();
                }
            }

            public class SP : IDisposable
            {
                List<IDisposable> sb_objs;
                public Generic.MPPro mpp;
                public Generic.MPProRiemann mppR; // 持久化黎曼投影模型
                INumVar[] pi;
                INumVar pi0;
                INumVar[] tau;
                IRange fpc;
                IRange linrm;
                IObjective objective;
                double[] lsy;
                double[] lpc_obj;
                double lse;
                double pc_obj;
                public Cplx cpx { get; private set; }

                Instance Instance;
                int k;
                List<int> active_binaries;
                public CT CT { get; set; }
                public int nd { get; set; }
                public bool comp_inf { get; set; }

                IQuadNumExpr nrm2;
                public double[] Inty { get; set; }
                public double Intq { get; set; }
                public double Intqf { get; set; }

                bool tau_based;
                double mis_w0;
                bool fcb;
                bool pi00;
                bool f0;
                public SP(Instance instance, int k, CT ct, int p, bool comp_inf, bool fcb, bool tau_based, bool pi00, double w0 = 1)
                {
                    sb_objs = new List<IDisposable>
                    {
                        mpp,
                        sdsp,
                        spsp,
                        bdg1_0,
                        bdg1_r,
                        bdg2,
                        kp1_0,
                        kp1p,
                        kp1_r,
                        PS
                    };
                    Instance = instance;
                    this.k = k;
                    this.tau_based = tau_based;
                    this.mis_w0 = w0;
                    this.CT = ct;
                    this.nd = p;
                    this.comp_inf = comp_inf;
                    this.pi00 = pi00;
                    this.fcb = fcb;
                    this.f0 = instance.Blocks[k].f == null || instance.Blocks[k].f.All(_ => _ == 0);
                }

                string pi0_s = "pi0";
                string pi_s = "p.";
                string tau_s = "t.";
                bool[] pi_used;
                IRange[] tau_a;
                IRange[] tau_yp;
                IRange[] tau_yn;
                public void Setup()
                {
                    cpx = new Cplx(true, CT.Lp(true));
                    if (CT == CT.Lp)
                        cpx.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Barrier);
                    else if (CT == CT.C)
                    {
                        cpx.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Primal);
                    }

                    pi = cpx.NumVarArray(Instance.CR.Length, 0, double.MaxValue, Instance.CR.Select(i => pi_s + i).ToArray());
                    pi_used = new bool[Instance.CR.Length];
                    pi0 = null;
                    if (!pi00 && CT != CT.C)
                    {
                        pi0 = cpx.NumVar(0, (comp_inf && (new[] { CT.L1, CT.Lp, CT.L1R }.Contains(CT))) || CT == CT.LI ? 1 : double.MaxValue);
                        pi0.Name = pi0_s;
                    }

                    foreach (int l in Instance.CV)
                    {
                        ILinearNumExpr cnt = cpx.LinearNumExpr();
                        if (Instance.Blocks[k].A.Columns[l] != null)
                        {
                            var col = Instance.Blocks[k].A.Columns[l];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                double v = col.Values[_i];
                                cnt.AddTerm(pi[i], v);
                                pi_used[i] = true;
                            }
                        }

                        if (CT == CT.C)
                            cpx.AddLe(cnt, Instance.Blocks[k].c[l]);
                        else
                            cpx.AddLe(cnt, cpx.Prod(pi0, Instance.Blocks[k].c[l]));
                    }

                    int n = Instance.BV.Length;
                    Func<int, double, ILinearNumExpr> get_tau_j_expression = (j, s) =>
                    {
                        ILinearNumExpr tau_expr = cpx.LinearNumExpr();
                        if (Instance.Blocks[k].B.Columns[j] != null)
                        {
                            var col = Instance.Blocks[k].B.Columns[j];
                            for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                            {
                                int i = col.NonZeroEntries[_i];
                                double v = col.Values[_i];
                                tau_expr.AddTerm(pi[i], s * v);
                                pi_used[i] = true;
                            }
                        }

                        if (fcb && !pi00 && !f0)
                            tau_expr.AddTerm(-s * Instance.Blocks[k].f[j], pi0);
                        return tau_expr;
                    };
                    if (tau_based || CT == CT.Lp)
                    {
                        double ub = double.MaxValue, lb = double.MinValue;
                        if (CT == CT.LI)
                        {
                            ub = 1;
                            lb = -1;
                        }

                        tau = cpx.NumVarArray(n, lb, ub, Instance.BV.Select(j => tau_s + j).ToArray());
                        tau_a = new IRange[n];
                        foreach (int j in Instance.BV)
                        {
                            var tau_expr = get_tau_j_expression(j, 1);
                            tau_expr.AddTerm(-1, tau[j]);
                            tau_a[j] = cpx.AddEq(tau_expr, 0);
                        }
                    }

                    if (CT != CT.C)
                    {
                        if (CT == CT.Lp)
                        {
                            if (nd == 2)
                            {
                                nrm2 = cpx.QuadNumExpr();
                                foreach (int j in Instance.BV)
                                    nrm2.AddTerm(1, tau[j], tau[j]);
                                if (!comp_inf)
                                    nrm2.AddTerm(1, pi0, pi0);
                                cpx.AddLe(nrm2, 1);
                            }
                            else if (nd == 4)
                            {
                                nrm2 = cpx.QuadNumExpr();
                                var tau_L2 = cpx.NumVarArray(n, 0, double.MaxValue);
                                foreach (int j in Instance.BV)
                                {
                                    cpx.AddGe(tau_L2[j], cpx.Prod(tau[j], tau[j]));
                                    nrm2.AddTerm(1, tau_L2[j], tau_L2[j]);
                                }

                                if (!comp_inf)
                                {
                                    var tau0_L2 = cpx.NumVar(0, double.MaxValue);
                                    cpx.AddGe(tau0_L2, cpx.Prod(1, pi0, pi0));
                                    nrm2.AddTerm(1, tau0_L2, tau0_L2);
                                }

                                cpx.AddLe(nrm2, 1);
                            }
                        }
                        else if (CT == CT.L1)
                        {
                            if (!Instance.MSB && (pi00 || !fcb || f0))
                            {
                                ILinearNumExpr nrm = cpx.LinearNumExpr();
                                foreach (int j in Instance.BV)
                                {
                                    if (Instance.Blocks[k].B.Columns[j] != null)
                                    {
                                        var col = Instance.Blocks[k].B.Columns[j];
                                        for (int _i = 0; _i < col.NonZeroEntries.Count; _i++)
                                        {
                                            int i = col.NonZeroEntries[_i];
                                            double v = col.Values[_i];
                                            nrm.AddTerm(pi[i], Math.Abs(v));
                                        }
                                    }

                                    if (!pi00)
                                        nrm.AddTerm(1, pi0);
                                    cpx.AddLe(nrm, 1);
                                }
                            }
                            else
                            {
                                var tau_L1 = cpx.NumVarArray(n, 0, double.MaxValue);
                                ILinearNumExpr nrm = cpx.LinearNumExpr();
                                foreach (int j in Instance.BV)
                                    nrm.AddTerm(1, tau_L1[j]);
                                if (!comp_inf)
                                    nrm.AddTerm(1, pi0);
                                cpx.AddEq(nrm, 1);
                                if (tau_based)
                                {
                                    foreach (int j in Instance.BV)
                                    {
                                        cpx.AddLe(tau[j], tau_L1[j]);
                                        cpx.AddGe(tau[j], cpx.Prod(-1, tau_L1[j]));
                                    }
                                }
                                else
                                {
                                    tau_yp = new IRange[n];
                                    tau_yn = new IRange[n];
                                    foreach (int j in Instance.BV)
                                    {
                                        foreach (double s in new[]
                                        {
                                            -1,
                                            1
                                        }

                                        )
                                        {
                                            ILinearNumExpr nrmj = get_tau_j_expression(j, s);
                                            nrmj.AddTerm(-1, tau_L1[j]);
                                            if (s == 1)
                                                tau_yp[j] = cpx.AddLe(nrmj, 0);
                                            else
                                                tau_yn[j] = cpx.AddLe(nrmj, 0);
                                        }
                                    }
                                }
                            }
                        }
                        else if (CT == CT.LI)
                        {
                            if (!tau_based)
                            {
                                tau_yp = new IRange[n];
                                foreach (int j in Instance.BV)
                                {
                                    foreach (double s in new[]
                                    {
                                        -1,
                                        1
                                    }

                                    )
                                    {
                                        if (s == -1 && !Instance.MSB && (pi00 || !fcb || f0))
                                            continue;
                                        ILinearNumExpr nrmj = get_tau_j_expression(j, s);
                                        if (s == 1)
                                            tau_yp[j] = cpx.AddLe(nrmj, 1);
                                        else
                                        {
                                            if (tau_yn == null)
                                                tau_yn = new IRange[n];
                                            tau_yn[j] = cpx.AddLe(nrmj, 1);
                                        }
                                    }
                                }
                            }
                        }
                        else if (CT == CT.CW)
                        {
                            linrm = null;
                        }
                        else
                        {
                            ILinearNumExpr nrm = cpx.LinearNumExpr();
                            double[] pi_coefs = new double[Instance.CR.Length];
                            double pi0_coef = 0;
                            if (CT == CT.MW)
                            {
                                foreach (int i in Instance.CR)
                                {
                                    double By = 0;
                                    if (Instance.Blocks[k].B.Rows[i] != null)
                                    {
                                        var row = Instance.Blocks[k].B.Rows[i];
                                        for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                                        {
                                            int j = row.NonZeroEntries[_j];
                                            double v = row.Values[_j];
                                            By += v * Inty[j];
                                        }
                                    }

                                    pi_coefs[i] = -Instance.Blocks[k].b[i] + By;
                                }

                                pi0_coef = Intq * 1.1;
                            }
                            else
                            {
                                if (CT == CT.MIS)
                                {
                                    bool exclude_null_rows = true;
                                    foreach (int i in Instance.CR)
                                    {
                                        double rowsum = exclude_null_rows ? (Instance.Blocks[k].B.Rows[i] == null ? 0 : Instance.Blocks[k].B.Rows[i].Values.Any(v => v != 0) ? 1 : 0) : 1;
                                        pi_coefs[i] = (rowsum > 0 ? 1 : 0);
                                    }

                                    pi0_coef = mis_w0;
                                }
                                else if (CT == CT.L1R)
                                {
                                    foreach (int i in Instance.CR)
                                    {
                                        double rowsum = Instance.Blocks[k].B.Rows[i] == null ? 0 : Instance.Blocks[k].B.Rows[i].Values.Sum(b => Math.Abs(b));
                                        pi_coefs[i] = rowsum;
                                    }

                                    if (!comp_inf)
                                        pi0_coef = 1;
                                    if (fcb && !f0)
                                        pi0_coef += Instance.BV.Sum(j => Math.Abs(Instance.Blocks[k].f[j]));
                                }
                            }

                            for (int i = 0; i < pi_coefs.Length; i++)
                            {
                                if (pi_coefs[i] != 0)
                                {
                                    nrm.AddTerm(pi_coefs[i], pi[i]);
                                    pi_used[i] = true;
                                }
                            }

                            if (!pi00 && pi0_coef > 0)
                                nrm.AddTerm(pi0_coef, pi0);
                            linrm = cpx.AddEq(nrm, 1);
                        }
                    }

                    if (tau_based)
                    {
                        ILinearNumExpr pib = cpx.LinearNumExpr();
                        var b = Instance.Blocks[k].b;
                        foreach (int i in Instance.CR)
                        {
                            if (b[i] != 0)
                            {
                                pib.AddTerm(pi[i], b[i]);
                                pi_used[i] = true;
                            }
                        }

                        objective = cpx.AddMaximize(pib);
                    }
                    else
                    {
                        lpc_obj = new double[Instance.CR.Length];
                        objective = cpx.AddMaximize();
                    }

                    lsy = Instance.BV.Select(j => -1.0).ToArray();
                    lse = double.MinValue;
                }

                Dictionary<double, Pi0SS> pi0ss = new Dictionary<double, Pi0SS>();
                public int CallsFeas { get; set; }
                public int CallsOpt { get; set; }
                public int CallsTotal { get; set; }

                public SSol Separate(double[] y, double ewfy, double fpi0, bool resol, out double[] yp)
                {
                    double efy = ewfy;
                    if (!f0)
                        efy += y.Prod(Instance.Blocks[k].f);
                    if (CT == CT.C)
                    {
                        fpi0 = 1;
                    }

                    yp = null;
                    if (fpi0 >= 0 && resol)
                    {
                        Pi0SS pi0_sol = null;
                        var pi0_sols_vals = pi0ss.Values.ToArray();
                        for (int k = pi0_sols_vals.Length - 1; k >= 0; k--)
                        {
                            if (Math.Abs(pi0_sols_vals[k].Pi0 - fpi0) < 1e-10)
                            {
                                pi0_sol = pi0_sols_vals[k];
                                break;
                            }
                        }

                        if (pi0_sol != null)
                        {
                            if (Instance.BV.All(j => Math.Abs(pi0_sol.Y[j] - y[j]) < 1e-6))
                            {
                                pi0_sol.Sub.ObjValue = pi0_sol.Sub.YObjValue - fpi0 * pc_obj;
                                return pi0_sol.Sub;
                            }
                        }
                    }

                    if (cpx == null)
                        Setup();
                    if (tau_based)
                    {
                        foreach (int j in Instance.BV)
                        {
                            if (lsy[j] != y[j])
                            {
                                cpx.SetLinearCoef(objective, -y[j], tau[j]);
                                lsy[j] = y[j];
                            }
                        }
                    }
                    else
                    {
                        if (Instance.BV.Any(j => lsy[j] != y[j]))
                        {
                            foreach (int i in Instance.CR)
                            {
                                double By = 0;
                                if (Instance.Blocks[k].B.Rows[i] != null)
                                {
                                    var row = Instance.Blocks[k].B.Rows[i];
                                    for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                                    {
                                        int j = row.NonZeroEntries[_j];
                                        double v = row.Values[_j];
                                        By += v * y[j];
                                    }
                                }

                                double pi_coef = Instance.Blocks[k].b[i] - By;
                                if (pi_coef != lpc_obj[i])
                                {
                                    cpx.SetLinearCoef(objective, pi_coef, pi[i]);
                                    lpc_obj[i] = pi_coef;
                                }
                            }

                            lsy = y.ToArray();
                        }
                    }

                    if (pi0 != null)
                    {
                        if (!pi00 && Math.Abs(efy - lse) > 1e-6)
                        {
                            pc_obj = ewfy;
                            if (tau == null || !fcb)
                                pc_obj = efy;
                            cpx.SetLinearCoef(objective, -pc_obj, pi0);
                            lse = efy;
                        }

                        UpdatePi0C(fpi0);
                    }

                    if (CT == CT.CW)
                    {
                        if (Intq == -1 || !tau_based)
                            throw new NotImplementedException();
                        double pi0_coef = Intqf * (1 + 1e-1) - efy;
                        double[] tau_coefs = Instance.BV.Select(j => (Inty != null ? Inty[j] : Instance.CY[j]) - y[j]).ToArray();
                        if (linrm == null)
                        {
                            ILinearNumExpr nrm = cpx.LinearNumExpr();
                            if (!pi00)
                                nrm.AddTerm(pi0, pi0_coef);
                            nrm.AddTerms(tau, tau_coefs);
                            linrm = cpx.AddLe(nrm, 1);
                        }
                        else
                        {
                            if (!pi00)
                                cpx.SetLinearCoef(linrm, pi0, pi0_coef);
                            cpx.SetLinearCoefs(linrm, tau, tau_coefs);
                        }
                    }

                    double start = cpx.GetTime();
                    bool solved = cpx.Solve();
                    var sts = cpx.GetCplexStatus();
                    SSol solution = new SSol
                    {
                        Pi = new double[pi.Length],
                        Time = cpx.GetTime() - start
                    };
                    if (!solved)
                        Console.WriteLine("SEPARATION_STATUS: " + CT + " " + sts);
                    if (!solved && !(CT == CT.C && sts == Cplex.CplexStatus.Unbounded))
                    {
                        return null;
                    }

                    if (sts == Cplex.CplexStatus.Unbounded)
                    {
                        if (CT == CT.C)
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
                                else if (nv.Name.StartsWith(tau_s))
                                {
                                    int j = int.Parse(nv.Name.Substring(tau_s.Length));
                                    if (solution.Tau == null)
                                        solution.Tau = new double[Instance.BV.Length];
                                    solution.Tau[j] = v;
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
                        if (CT == CT.C)
                        {
                            solution.Pi0 = pi00 ? 0 : 1;
                            solution.Pi0SP = 0;
                            solution.YObjValue = solution.ObjValue;
                            solution.ObjValue -= solution.Pi0 * pc_obj;
                        }
                        else
                        {
                            solution.Pi0 = pi00 ? 0 : cpx.GetValue(pi0);
                            if (fpc != null)
                            {
                                solution.Pi0SP = cpx.GetDual(fpc);
                                if (CT != CT.Lp)
                                {
                                    double[] pi0_lower = new double[1], pi0_upper = new double[1];
                                    cpx.GetRHSSA(pi0_lower, pi0_upper, new[] { fpc });
                                    solution.Pi0AR = new[]
                                    {
                                        pi0_lower[0],
                                        pi0_upper[0]
                                    };
                                }
                            }

                            solution.YObjValue = solution.ObjValue - solution.Pi0 * pc_obj;
                        }

                        for (int i = 0; i < pi.Length; i++)
                        {
                            if (pi_used[i])
                                solution.Pi[i] = cpx.GetValue(pi[i]);
                        }

                        if (tau != null)
                        {
                            solution.Tau = new double[tau.Length];
                            yp = cpx.GetDuals(tau_a);
                            solution.Tau = cpx.GetValues(tau);
                            if (!fcb && Instance.Blocks[k].f != null)
                                foreach (int j in Instance.BV)
                                    solution.Tau[j] -= solution.Pi0 * Instance.Blocks[k].f[j];
                        }
                        else if (tau_yp != null)
                        {
                            yp = y.ToArray();
                            foreach (int j in Instance.BV)
                            {
                                yp[j] += cpx.GetDual(tau_yp[j]);
                                if (tau_yn != null)
                                    yp[j] -= cpx.GetDual(tau_yn[j]);
                            }
                        }
                        else
                        {
                            double[] y_dir = null;
                            if (CT == CT.L1R || CT == CT.L1)
                                y_dir = Instance.BV.Select(j => 1.0).ToArray();
                            else if (CT == CT.MW)
                                y_dir = Inty ?? Instance.CY;
                            else if (CT == CT.CW)
                                y_dir = Instance.BV.Select(j => (Inty != null ? Inty[j] : Instance.CY[j]) - y[j]).ToArray();
                            if (y_dir != null)
                                yp = Instance.BV.Select(j => y[j] + solution.ObjValue * y_dir[j]).ToArray();
                        }
                    }

                    if (nrm2 != null)
                    {
                        double l2norm = cpx.GetValue(nrm2);
                        if (l2norm < 1)
                        {
                            double scale = 1 / l2norm;
                            solution.Pi0 *= scale;
                            solution.Pi = solution.Pi.Times(scale);
                            if (solution.Tau != null)
                                solution.Tau = solution.Tau.Times(scale);
                        }
                    }

#if MIPLIB_MIS
                    // MIS normalization may amplify absolute LP feasibility tolerances.
                    // Repair only through original -x_j >= -U_j rows; never relax acceptance.
                    if (CT == CT.MIS && solution.Tau == null)
                    {
                        double divisor = solution.Pi0 > 0 ? solution.Pi0 : 1.0;
                        var cert = solution.Pi.Select(v => Math.Max(0.0, v / divisor)).ToArray();
                        int repairs = 0;
                        foreach (int j in Instance.CV)
                        {
                            var col = Instance.Blocks[k].A.Columns[j];
                            if (col == null)
                                continue;
                            double lhs = 0, magnitude = 0;
                            for (int t = 0; t < col.NonZeroEntries.Count; t++)
                            {
                                double term = cert[col.NonZeroEntries[t]] * col.Values[t];
                                lhs += term;
                                magnitude += Math.Abs(term);
                            }

                            double target = solution.Pi0 > 0 ? Instance.Blocks[k].c[j] : 0;
                            double excess = lhs - target;
                            if (excess <= 0)
                                continue;
                            int boundRow = -1;
                            double boundCoef = 0;
                            for (int t = 0; t < col.NonZeroEntries.Count; t++)
                            {
                                int i = col.NonZeroEntries[t];
                                var row = Instance.Blocks[k].A.Rows[i];
                                if (col.Values[t] < 0 && row.NonZeroEntries.Count == 1 && Instance.Blocks[k].B.Rows[i] == null)
                                {
                                    boundRow = i;
                                    boundCoef = col.Values[t];
                                    break;
                                }
                            }

                            if (boundRow < 0)
                            {
                                if (excess <= 1e-10 * (1 + Math.Abs(target) + magnitude))
                                    continue;
                                using (var polish = new Cplex())
                                {
                                    polish.SetOut(null);
                                    polish.SetParam(Cplex.Param.Threads, 1);
                                    polish.SetParam(Cplex.Param.Simplex.Tolerances.Feasibility, 1e-9);
                                    polish.SetParam(Cplex.Param.Simplex.Tolerances.Optimality, 1e-9);
                                    var pv = polish.NumVarArray(cert.Length, 0, double.MaxValue);
                                    var dv = polish.NumVarArray(cert.Length, 0, double.MaxValue);
                                    for (int i = 0; i < cert.Length; i++)
                                    {
                                        polish.AddLe(polish.Diff(pv[i], dv[i]), cert[i]);
                                        polish.AddGe(polish.Sum(pv[i], dv[i]), cert[i]);
                                    }

                                    foreach (int jj in Instance.CV)
                                    {
                                        var cc = Instance.Blocks[k].A.Columns[jj];
                                        if (cc == null)
                                            continue;
                                        var expr = polish.LinearNumExpr();
                                        for (int tt = 0; tt < cc.NonZeroEntries.Count; tt++)
                                            expr.AddTerm(cc.Values[tt], pv[cc.NonZeroEntries[tt]]);
                                        polish.AddLe(expr, solution.Pi0 > 0 ? Instance.Blocks[k].c[jj] : 0);
                                    }

                                    polish.AddMinimize(polish.Sum(dv));
                                    if (!polish.Solve())
                                        throw new InvalidOperationException("MIS dual certificate polishing failed");
                                    cert = polish.GetValues(pv);
                                    repairs++;
                                    MechanismAudit.Emit("mis_dual_polish", new { column = j, excess, adjustment = polish.ObjValue });
                                }

                                break;
                            }

                            cert[boundRow] += (excess + 1e-10 * (1 + Math.Abs(target) + magnitude)) / (-boundCoef);
                            repairs++;
                        }

                        foreach (int j in Instance.CV)
                        {
                            var col = Instance.Blocks[k].A.Columns[j];
                            if (col == null)
                                continue;
                            double lhs = 0;
                            for (int t = 0; t < col.NonZeroEntries.Count; t++)
                                lhs += cert[col.NonZeroEntries[t]] * col.Values[t];
                            double target = solution.Pi0 > 0 ? Instance.Blocks[k].c[j] : 0;
                            if (lhs - target > 1e-8 * (1 + Math.Abs(target)))
                                throw new InvalidOperationException("MIS repaired certificate verification failed: " + j);
                        }

                        solution.Pi = cert.Select(v => v * divisor).ToArray();
                        if (repairs > 0)
                            MechanismAudit.Emit("mis_dual_bound_repair", new { repairs, pi0 = solution.Pi0 });
                        double value = 0;
                        foreach (int i in Instance.CR)
                        {
                            double by = 0;
                            var row = Instance.Blocks[k].B.Rows[i];
                            if (row != null)
                                for (int t = 0; t < row.NonZeroEntries.Count; t++)
                                    by += row.Values[t] * y[row.NonZeroEntries[t]];
                            value += solution.Pi[i] * (Instance.Blocks[k].b[i] - by);
                        }

                        solution.ObjValue = value - solution.Pi0 * pc_obj;
                    }

#endif
                    if (fpi0 >= 0)
                    {
                        if (pi0ss.ContainsKey(fpi0))
                        {
                            var pi0_sol = pi0ss[fpi0];
                            pi0_sol.Pi0 = fpi0;
                            pi0_sol.Y = y;
                            pi0_sol.Sub = solution;
                        }
                        else
                        {
                            pi0ss[fpi0] = new Pi0SS
                            {
                                Pi0 = fpi0,
                                Sub = solution,
                                Y = y
                            };
                        }
                    }

                    return solution;
                }

                CFLP_DSP sdsp = null;
                CFLP_PSP spsp = null;
                List<SSSol> ssols = new List<SSSol>();
                public CInf SeparateSJ1(double[] y, bool light, out double obj_value, out double time, out bool red)
                {
                    if (Instance.SName != "CFLP")
                        throw new System.ArgumentException();
                    if (ssols.Count > 0)
                    {
                        for (int ss = ssols.Count - 1; ss >= 0; ss--)
                        {
                            var sol = ssols[ss];
                            if (Instance.BV.All(j => Math.Abs(sol.Y[j] - y[j]) < 1e-6))
                            {
                                time = 0;
                                obj_value = sol.ObjValue;
                                red = true;
                                return sol.Cut.Clone();
                            }
                        }
                    }

                    red = false;
                    var cflp = Instance.CInstance as FL.Instance;
                    CInf s = SolveS(cflp, y, light, out obj_value, out time);
                    ssols.Add(new SSSol() { Cut = s, ObjValue = obj_value, Y = y.ToArray() });
                    return s;
                }

                public static CInf SolveS(FL.Instance cflp, double[] y, bool light, out double obj_value, out double time)
                {
                    List<int> Jp = new List<int>();
                    List<int> J0 = new List<int>();
                    foreach (int j in cflp.J)
                    {
                        if (y[j] > 0)
                            Jp.Add(j);
                        else
                            J0.Add(j);
                    }

                    Cplx cplex = new Cplx(true);
                    INumVar[] alpha = cplex.NumVarArray(cflp.I.Length, 0, double.MaxValue);
                    INumVar[] beta = cplex.NumVarArray(Jp.Count, 0, double.MaxValue);
                    INumVar[][] nu = null;
                    if (!light)
                        nu = new INumVar[Jp.Count][];
                    ILinearNumExpr obj = cplex.LinearNumExpr();
                    for (int j1 = 0; j1 < Jp.Count; j1++)
                    {
                        if (!light)
                            nu[j1] = cplex.NumVarArray(cflp.I.Length, 0, double.MaxValue);
                        int j = Jp[j1];
                        obj.AddTerm(beta[j1], -cflp.S[j] * y[j]);
                    }

                    foreach (int i in cflp.I)
                    {
                        obj.AddTerm(1, alpha[i]);
                        for (int j1 = 0; j1 < Jp.Count; j1++)
                        {
                            int j = Jp[j1];
                            if (!light)
                                obj.AddTerm(nu[j1][i], -y[j]);
                            ILinearNumExpr cnt = cplex.LinearNumExpr();
                            cnt.AddTerm(1, alpha[i]);
                            cnt.AddTerm(-cflp.D[i], beta[j1]);
                            if (!light)
                                cnt.AddTerm(-1, nu[j1][i]);
                            cplex.AddLe(cnt, cflp.C[j][i]);
                        }
                    }

                    cplex.AddMaximize(obj);
                    CInf s = null;
                    time = -1;
                    obj_value = -1;
                    double start = cplex.GetTime();
                    if (cplex.Solve())
                    {
                        time = cplex.GetTime() - start;
                        obj_value = cplex.ObjValue;
                        double[] alpha_v = cplex.GetValues(alpha);
                        double[] be = new double[cflp.J.Length];
                        double[][] nu_v = new double[cflp.J.Length][];
                        for (int j1 = 0; j1 < Jp.Count; j1++)
                        {
                            int j = Jp[j1];
                            be[j] = cplex.GetValue(beta[j1]);
                            if (!light)
                                nu_v[j] = cplex.GetValues(nu[j1]);
                        }

                        var start_time = DateTime.Now;
                        Parallel.ForEach(light ? cflp.J.ToList() : J0, j =>
                        {
                            nu_v[j] = new double[cflp.I.Length];
                            double[] ratios = new double[cflp.I.Length];
                            List<int> items = new List<int>();
                            foreach (int i in cflp.I)
                            {
                                double r = (alpha_v[i] - cflp.C[j][i]) / cflp.D[i];
                                if (r > 0)
                                    items.Add(i);
                                ratios[i] = r;
                            }

                            double ratio = SolveKPD(cflp.D, ratios, items, cflp.S[j]);
                            be[j] = ratio;
                            foreach (int i in cflp.I)
                            {
                                if (ratios[i] > ratio)
                                    nu_v[j][i] = (ratios[i] - ratio) * cflp.D[i];
                            }
                        });
                        time += (DateTime.Now - start_time).TotalSeconds;
                        s = new CInf(1, new double[cflp.J.Length], alpha_v.Sum(), false);
                        Parallel.ForEach(cflp.J, j =>
                        {
                            s.Y[j] = be[j] * cflp.S[j] + nu_v[j].Sum();
                        });
                    }

                    cplex.Clear();
                    return s;
                }

                public CInf SeparateS(double[] y, bool pc, bool light, out double obj_value, out double time, out bool rd)
                {
                    if (Instance.SName != "CFLP")
                        throw new System.ArgumentException();
                    if (ssols.Count > 0)
                    {
                        for (int ss = ssols.Count - 1; ss >= 0; ss--)
                        {
                            var sol = ssols[ss];
                            if (Instance.BV.All(j => Math.Abs(sol.Y[j] - y[j]) < 1e-6))
                            {
                                time = 0;
                                obj_value = sol.ObjValue;
                                rd = true;
#if NETWORK
                                return Instance.ExactOraclePoints ? sol.Cut.Clone() : sol.Cut;
#else
                                return sol.Cut;
#endif
                            }
                        }
                    }

                    rd = false;
                    var cflp = Instance.CInstance as FL.Instance;
                    if (sdsp == null)
                    {
                        if (cpx == null)
                            cpx = new Cplx();
                        else
                            cpx.ClearModel();
                        cpx.SetParam(ILOG.CPLEX.Cplex.Param.RootAlgorithm, ILOG.CPLEX.Cplex.Algorithm.Network);
                        sdsp = new CFLP_DSP(cflp, cpx, light);
                    }

                    sdsp.Separate(y, out obj_value, out time, out double[] alpha_v, out double[] be, out double[][] nu_v);
                    if (pc)
                    {
                        List<int> J0 = new List<int>();
                        if (light)
                        {
                            J0 = cflp.J.ToList();
                            nu_v = new double[cflp.J.Length][];
                        }
                        else
                        {
                            foreach (int j in cflp.J)
                            {
                                if (y[j] == 0)
                                    J0.Add(j);
                            }
                        }

                        var start_time = DateTime.Now;
                        Parallel.ForEach(J0, j =>
                        {
                            double[] ph_nu = new double[cflp.I.Length];
                            double[] ratios = new double[cflp.I.Length];
                            List<int> items = new List<int>();
                            foreach (int i in cflp.I)
                            {
                                double r = (alpha_v[i] - cflp.C[j][i]) / cflp.D[i];
                                if (r > 0)
                                    items.Add(i);
                                ratios[i] = r;
                            }

                            double ratio = SolveKPD(cflp.D, ratios, items, cflp.S[j]);
                            double ph_beta = ratio;
                            foreach (int i in cflp.I)
                            {
                                if (ratios[i] > ratio)
                                    ph_nu[i] = (ratios[i] - ratio) * cflp.D[i];
                            }

                            double ph_coef = cflp.S[j] * ph_beta + ph_nu.Sum();
                            double cpx_coef = cflp.S[j] * be[j] + (nu_v[j] == null ? 0 : nu_v[j].Sum());
                            if (ph_coef < cpx_coef)
                            {
                                be[j] = ph_beta;
                                nu_v[j] = ph_nu;
                            }
                        });
                        time += (DateTime.Now - start_time).TotalSeconds;
                    }

                    CInf s = new CInf(1, new double[cflp.J.Length], alpha_v.Sum(), false);
                    Parallel.ForEach(cflp.J, j =>
                    {
                        s.Y[j] = be[j] * cflp.S[j] + (nu_v[j] == null ? 0 : nu_v[j].Sum());
                    });
                    ssols.Add(new SSSol() { Cut = s, ObjValue = obj_value, Y = y.ToArray() });
                    return s;
                }

                public CInf SeparateSP(double[] y, bool pc, bool yb, out double obj_value, out double time, out bool rd)
                {
                    if (Instance.SName != "CFLP")
                        throw new System.ArgumentException();
                    if (ssols.Count > 0)
                    {
                        for (int ss = ssols.Count - 1; ss >= 0; ss--)
                        {
                            var sol = ssols[ss];
                            if (Instance.BV.All(j => Math.Abs(sol.Y[j] - y[j]) < 1e-6))
                            {
                                time = 0;
                                obj_value = sol.ObjValue;
                                rd = true;
#if NETWORK
                                return Instance.ExactOraclePoints ? sol.Cut.Clone() : sol.Cut;
#else
                                return sol.Cut;
#endif
                            }
                        }
                    }

                    rd = false;
                    var cflp = Instance.CInstance as FL.Instance;
                    if (spsp == null)
                    {
                        if (cpx == null)
                            cpx = new Cplx();
                        else
                            cpx.ClearModel();
                        cpx.SetParam(Cplex.Param.RootAlgorithm, Cplex.Algorithm.Dual);
                        spsp = new CFLP_PSP(cflp, cpx, yb);
                    }

                    spsp.Separate(y, out obj_value, out time, out double[] alpha_v, out double[] rc);
                    CInf s = new CInf(1, new double[cflp.J.Length], alpha_v.Sum(), false);
                    if (pc || yb)
                    {
                        var start_time = DateTime.Now;
                        Parallel.ForEach(cflp.J, j =>
                        {
                            double[] ph_nu = new double[cflp.I.Length];
                            double[] ratios = new double[cflp.I.Length];
                            List<int> items = new List<int>();
                            foreach (int i in cflp.I)
                            {
                                double r = (alpha_v[i] - cflp.C[j][i]) / cflp.D[i];
                                if (r > 0)
                                    items.Add(i);
                                ratios[i] = r;
                            }

                            double ratio = SolveKPD(cflp.D, ratios, items, cflp.S[j]);
                            double ph_beta = ratio;
                            foreach (int i in cflp.I)
                            {
                                if (ratios[i] > ratio)
                                    ph_nu[i] = (ratios[i] - ratio) * cflp.D[i];
                            }

                            double ph_coef = cflp.S[j] * ph_beta + ph_nu.Sum();
                            if (rc != null)
                            {
                                double cpx_coef = -rc[j];
                                if (ph_coef < cpx_coef)
                                    s.Y[j] = ph_coef;
                                else
                                    s.Y[j] = cpx_coef;
                            }
                            else
                                s.Y[j] = ph_coef;
                        });
                        time += (DateTime.Now - start_time).TotalSeconds;
                    }
                    else
                    {
                        s.Y = rc.Times(-1);
                    }

                    ssols.Add(new SSSol() { Cut = s, ObjValue = obj_value, Y = y.ToArray() });
                    return s;
                }

                Sliced.PhIR bdg1_r = null;
                Sliced.Ph0 bdg1_0 = null;
                Sliced.PhII bdg2 = null;
                KP.PhID kp1_r = null;
                KP.PhID kp1_0 = null;
                KP.PhIPC kp1p = null;
                PSep PS = null;
                public Sliced.Solution SeparateTPh(int k, double[] y, double e, double th, bool tsr0, bool tsvi1, bool tsvi2)
                {
                    if (Instance.Blocks[k].SliceInfo == null)
                        throw new System.ArgumentException();
                    List<int> first_stage_J = Instance.AV.ToList();
                    if (bdg1_r == null)
                        bdg1_r = new Sliced.PhIR(Instance.Blocks[k], CT, nd, comp_inf, tsvi1, tau_based, tsr0, mis_w0);
                    var tp_sol = bdg1_r.Solve(y, e, first_stage_J, th);
                    if (tp_sol == null)
                    {
                        if (bdg1_0 == null)
                            bdg1_0 = new Sliced.Ph0(Instance.Blocks[k].SliceInfo, CT, nd, tsvi1, tau_based, tsr0);
                        tp_sol = bdg1_0.Solve(y, th);
                        if (tsvi1)
                            return tp_sol;
                    }

                    if (tp_sol == null || tp_sol.ObjValue <= 1e-6)
                        return null;
                    var J2 = y.IndLe(!tsvi1 || CT == CT.C ? 1 : 1e-6);
                    if (bdg2 == null)
                        bdg2 = new Sliced.PhII(Instance.Blocks[k], tsvi2);
                    bdg2.Separate(J2, tp_sol);
                    return tp_sol;
                }

                public KP.Solution SeparateKP(int k, double[] y, double e, double th, bool f_norm, bool feasibility_first, bool tsr0, bool tsvi1, bool tsvi2, out double[] yp)
                {
                    if (Instance.Blocks[k].KPInfo == null)
                        throw new System.ArgumentException();
                    bool all_stage1 = true;
                    List<int> J1 = all_stage1 ? Instance.AV.ToList() : y.IndG(1e-6);
                    KP.Solution kp_sol;
                    if (feasibility_first && CT != CT.C)
                    {
                        if (kp1_0 == null)
                            kp1_0 = new KP.PhID(Instance.Blocks[k], CT, nd, f_norm, comp_inf, tsvi1, tau_based, true, tsr0, mis_w0, Intq, Inty);
                        kp_sol = kp1_0.Solve(y, e, Instance.AV, th, out yp);
                        if (kp_sol.ObjValue <= 1e-6)
                        {
                            if (kp1_r == null)
                                kp1_r = new KP.PhID(Instance.Blocks[k], CT, nd, f_norm, comp_inf, tsvi1, tau_based, false, tsr0, mis_w0, Intq, Inty);
                            kp_sol = kp1_r.Solve(y, e, J1, th, out yp);
                        }
                    }
                    else
                    {
                        if (kp1_r == null)
                            kp1_r = new KP.PhID(Instance.Blocks[k], CT, nd, f_norm, comp_inf, tsvi1, tau_based, false, tsr0, mis_w0, Intq, Inty);
                        kp_sol = kp1_r.Solve(y, e, J1, th, out yp);
                        if (kp_sol == null && !all_stage1)
                        {
                            if (kp1_0 == null)
                                kp1_0 = new KP.PhID(Instance.Blocks[k], CT, nd, f_norm, comp_inf, tsvi1, tau_based, true, tsr0, mis_w0, Intq, Inty);
                            kp_sol = kp1_0.Solve(y, e, Instance.AV, th, out yp);
                            if (tsvi1)
                                return kp_sol;
                        }
                    }

                    if (kp_sol == null || kp_sol.ObjValue <= 1e-6)
                        return null;
                    var J2 = y.IndLe(!tsvi1 || CT == CT.C ? 1 : 1e-6);
                    KP.SeparatePhII(J2, kp_sol, Instance.Blocks[k], tsvi2);
                    return kp_sol;
                }

                public CInf SeparateP(int k, double[] y, double bm, bool ph, bool yb, double y_t, bool resol, out double obj_value, out double time, out bool red)
                {
                    using var auditOracle = new MechanismAudit.OracleScope();
                    time = 0;
                    double rhsScale = double.IsNaN(bm) ? 1.0 : bm;
                    if (resol && ssols.Count > 0)
                    {
                        for (int ss = ssols.Count - 1; ss >= 0; ss--)
                        {
                            var sol = ssols[ss];
#if NETWORK
                            if (sol.RightHandScale == rhsScale && Instance.BV.All(j => Instance.ExactOraclePoints ? sol.Y[j] == y[j] : Math.Abs(sol.Y[j] - y[j]) < y_t))
#else
                            if (sol.RightHandScale == rhsScale && Instance.BV.All(j => Math.Abs(sol.Y[j] - y[j]) < y_t))
#endif
                            {
                                obj_value = sol.ObjValue;
                                red = true;
#if NETWORK
                                return Instance.ExactOraclePoints ? sol.Cut.Clone() : sol.Cut;
#else
                                return sol.Cut;
#endif
                            }
                        }
                    }

                    red = false;
                    CInf ci = null;
#if ASSIGNMENT_ORACLE
                    if (Instance.SName == SingleUflp.Tag)
                    {
                        var timer = System.Diagnostics.Stopwatch.StartNew();
                        ci = SingleUflp.Separate(Instance, y, rhsScale, out obj_value);
                        time = timer.Elapsed.TotalSeconds;
                    }
                    else if (Instance.Blocks[k].KPInfo != null)
#else
                    if (Instance.Blocks[k].KPInfo != null)
#endif
                    {
                        if (kp1p == null)
                            kp1p = new KP.PhIPC(Instance.Blocks[k].KPInfo, yb);
                        var kp_sol = kp1p.Separate(y, bm, out double[] rc, true);
                        if (kp_sol == null)
                            throw new System.Exception("What?");
                        obj_value = kp_sol.YObjValue;
                        ci = new CInf(kp_sol.Pi0, new double[Instance.BV.Length], kp_sol.Pi.Prod(Instance.Blocks[k].KPInfo.b0), false);
                        if (ph || yb)
                        {
                            var J2 = rc == null ? Instance.BV.ToList() : y.IndLe(1e-6);
                            KP.SeparatePhII(J2, kp_sol, Instance.Blocks[k], true);
                            foreach (int j in J2)
                            {
                                double piB = kp_sol.Tau[j] + kp_sol.Pi0 * Instance.Blocks[k].f[j];
                                if (rc != null)
                                {
                                    double cpx_coef = -rc[j];
                                    if (piB < cpx_coef)
                                        ci.Y[j] = piB;
                                    else
                                        ci.Y[j] = cpx_coef;
                                }
                                else
                                    ci.Y[j] = piB;
                            }

                            foreach (int j in Instance.BV.Except(J2))
                                ci.Y[j] = -rc[j];
                        }
                        else
                        {
                            ci.Y = rc.Times(-1);
                        }

                        time = kp_sol.Time;
                    }
                    else if (Instance.SName == "UFLP")
                    {
                        obj_value = 0;
                        var __c = Instance.Blocks[k].c;
                        var __o = Instance.Blocks[k].O;
                        double __u = 1;
                        if (!double.IsNaN(bm))
                            __u *= bm;
                        double bc = -1;
                        List<int> __J = new List<int>();
                        foreach (int j in __o)
                        {
                            __J.Add(j);
                            __u -= y[j];
                            if (__u <= 0)
                            {
                                bc = __c[j];
                                break;
                            }
                        }

                        ci = new CInf(1, new double[Instance.BV.Length], bc, false);
                        obj_value = bc;
                        foreach (var j in __J)
                        {
                            ci.Y[j] = -Math.Max(0, bc - __c[j]);
                            obj_value += ci.Y[j] * y[j];
                        }
                    // Console.WriteLine(""); // UFLP调试输出，已关闭
                    }
                    else
                    {
                        if (PS == null)
                            PS = new PSep(Instance, k, yb, y);
                        var gp_sol = PS.Separate(y, bm, out double[] rc, true);
                        obj_value = gp_sol.YObjValue;
                        ci = new CInf(gp_sol.Pi0, new double[Instance.BV.Length], gp_sol.Pi.Prod(Instance.Blocks[k].b), false);
                        if (rc != null)
                            ci.Y = rc.Times(-1);
                        else
                        {
                            foreach (int i in PS.yc_ind.Where(i => gp_sol.Pi[i] != 0))
                            {
                                var row = Instance.Blocks[k].B.Rows[i];
                                for (int _j = 0; _j < row.NonZeroEntries.Count; _j++)
                                {
                                    int j = row.NonZeroEntries[_j];
                                    double v = row.Values[_j];
                                    ci.Y[j] += v * gp_sol.Pi[i];
                                }
                            }
                        }

                        time = gp_sol.Time;
                    }

                    if (resol)
#if NETWORK
                        ssols.Add(new SSSol() { Cut = Instance.ExactOraclePoints ? ci.Clone() : ci, ObjValue = obj_value, Y = y.ToArray(), RightHandScale = rhsScale });
#else
                        ssols.Add(new SSSol() { Cut = ci, ObjValue = obj_value, Y = y.ToArray(), RightHandScale = rhsScale });
#endif
                    return ci;
                }

                public void ResetKPP()
                {
#if NETWORK
                    // Mean scaling occurs after the initial generic LP solve.
                    // Its cached LP objective and oracle values must use the new units.
                    if (PS != null)
                        PS.Reset();
                    ssols.Clear();
#endif
                    if (kp1p != null)
                        kp1p.Reset();
                }

                public static double SolveKPD(double[] weights, double[] pwr, List<int> items, double capacity)
                {
                    double rc = capacity;
                    foreach (int item in items.OrderByDescending(item => pwr[item]))
                    {
                        rc -= weights[item];
                        if (rc < 0)
                        {
                            return pwr[item];
                        }
                    }

                    return 0;
                }

                public static double SolveKPB(double[] weights, double[] pwr, List<int> items, double capacity, double initial_ratio, int theta = 25, int median_size = 3)
                {
                    double rc = capacity;
                    List<int> N_0 = new List<int>(), N_1 = new List<int>(), N_f = items.ToList();
                    Func<double> GetMedianRatio = () =>
                    {
                        if (N_f.Count < median_size)
                            return N_f.Average(i => pwr[i]);
                        return Enumerable.Range(0, median_size).Select(p => pwr[N_f[p]]).OrderByDescending(r => r).ElementAt(median_size / 2);
                    };
                    double ratio;
                    if (initial_ratio > 0)
                    {
                        ratio = -1;
                        double min_dist_to_initial_ratio = double.MaxValue;
                        foreach (int p in items)
                        {
                            double dist = Math.Abs(pwr[p] - initial_ratio);
                            if (dist < min_dist_to_initial_ratio)
                            {
                                min_dist_to_initial_ratio = dist;
                                ratio = pwr[p];
                            }
                        }
                    }
                    else
                    {
                        ratio = GetMedianRatio();
                    }

                    while (true)
                    {
                        List<int> N_g = new List<int>();
                        List<int> N_l = new List<int>();
                        List<int> N_e = new List<int>();
                        double S1 = 0, S2 = 0;
                        foreach (int p in N_f)
                        {
                            if (pwr[p] > ratio)
                            {
                                N_g.Add(p);
                                S1 += weights[p];
                            }
                            else if (pwr[p] == ratio)
                            {
                                N_e.Add(p);
                                S2 += weights[p];
                            }
                            else
                                N_l.Add(p);
                        }

                        S2 += S1;
                        if (S1 < rc && S2 >= rc)
                            break;
                        if (S1 >= rc)
                        {
                            N_0.AddRange(N_l);
                            N_0.AddRange(N_e);
                            N_f = N_g;
                        }
                        else if (S2 < rc)
                        {
                            N_1.AddRange(N_g);
                            N_1.AddRange(N_e);
                            N_f = N_l;
                            rc -= S2;
                        }

                        if (N_f.Count == 0)
                        {
                            throw new System.Exception("WHATT??");
                        }

                        if (N_f.Count <= theta)
                        {
                            ratio = SolveKPD(weights, pwr, N_f, rc);
                            break;
                        }

                        ratio = GetMedianRatio();
                    }

                    return ratio;
                }

                public void UpdatePi0C(double fpi0)
                {
                    if (fpi0 >= 0)
                    {
                        if (fpc == null)
                            fpc = cpx.AddEq(pi0, fpi0);
                        else
                            fpc.SetBounds(fpi0, fpi0);
                    }
                    else
                    {
                        if (fpc != null)
                        {
                            cpx.Remove(fpc);
                            fpc = null;
                        }
                    }
                }

                public void Dispose()
                {
                    cpx?.Clear();
                    if (mppR != null)
                    {
                        mppR.Dispose();
                        mppR = null;
                    }

                    foreach (IDisposable sb in sb_objs)
                    {
                        sb?.Dispose();
                    }
                }
            }

            public class Output
            {
                public int Iterations { get; set; }
                public List<IterationInfo> IterationOutputs { get; set; }
                public double Time { get; set; }
                public double SubTime { get; set; }
                public double MasterTime { get; set; }
                public double TestTime { get; set; }
                public double ObjectiveValue { get; set; }
                public double[] Y { get; set; }
                public double FixedCost { get; set; }
                public int ActiveBinaries { get; set; }
                public double UB { get; set; }
                public double LB { get; set; }

                public double Gap
                {
                    get
                    {
                        return UB - LB;
                    }
                }

                public Termination TerminationReason { get; set; }

                public Output()
                {
                    IterationOutputs = new List<IterationInfo>();
                    UB = double.MaxValue / 4;
                    LB = double.MinValue / 4;
                    TerminationReason = Termination.Optimal;
                    Iterations = 0;
                }

                public void UpdateInfo(ParameterSet parameters)
                {
                    if (IterationOutputs.Count == 0)
                        return;
                    var final = IterationOutputs.Last();
                    SubTime += final.SubTimes.Sum();
                    MasterTime += final.MasterTime;
                    TestTime += final.TestTime;
                    Time = SubTime + MasterTime + TestTime;
                    FixedCost = final.OpenFacilitiesCost;
                    ActiveBinaries = final.ActiveBinaries;
                    LB = final.MasterObjectiveValue;
                    var obj = final.SubObjectiveValues.Sum() + final.OpenFacilitiesCost;
                    if (UB > obj)
                    {
                        UB = obj;
                        Y = final.Y.ToArray();
                    }

                    ObjectiveValue = UB;
                    if (parameters.IMax > 0 && Iterations == parameters.IMax)
                    {
                        TerminationReason = Termination.Iteration;
                    }
                    else if (parameters.Tlim > 0 && Time >= parameters.Tlim)
                    {
                        TerminationReason = Termination.Time;
                    }
                    else if (Gap > 0.00000001 && Gap <= parameters.Conv)
                    {
                        TerminationReason = Termination.Gap;
                    }
                    else
                    {
                        TerminationReason = Termination.Optimal;
                    }
                }

                public List<int> GetOpenFacilities(bool one_based = false)
                {
                    List<int> openFacilities = new List<int>();
                    for (int i = 0; i < Y.Length; i++)
                    {
                        if (Y[i] == 1)
                            openFacilities.Add(one_based ? (i + 1) : i);
                    }

                    return openFacilities;
                }

                public void Add(IterationInfo output)
                {
                    IterationOutputs.Add(output);
                    Iterations++;
                }
            }

            public class IterationInfo
            {
                public double MasterObjectiveValue { get; set; }
                public double[] SubObjectiveValues { get; set; }
                public double MasterTime { get; set; }
                public double[] SubTimes { get; set; }
                public double TestTime { get; set; }
                public double[] Y { get; set; }
                public double PredictionErrorY { get; set; }
                public double PredictionErrorLB { get; set; }
                public double UB { get; set; }
                public double LB { get; set; }

                public double Gap
                {
                    get
                    {
                        return UB - LB;
                    }
                }

                public SSol[] SubSolutions { get; set; }
                public double OpenFacilitiesCost { get; set; }
                public int ActiveBinaries { get; set; }
                public double[] E { get; set; }

                public double CalculateBinaryCost(double[] f)
                {
                    double binaryCost = 0;
                    for (int i = 0; i < f.Length; i++)
                    {
                        if (Y[i] == 1)
                            binaryCost += f[i];
                    }

                    return binaryCost;
                }

                public IterationInfo()
                {
                    PredictionErrorY = -1;
                }
            }
        }
    }
}
