// © 2024 Mojtaba Hosseini (mojtaba-hosseini@uiowa.edu) and John Turner (john.turner@uci.edu)
// The code below is supplementary to the paper “Deepest Cuts for Benders Decomposition”, Operations Research manuscript #OPRE-2021-08-503
// All rights reserved.
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using ILOG.Concert;
using ILOG.CPLEX;

namespace DBD
{
    public class FL
    {
        public class Instance
        {
            public int[] J { get; set; }
            public int[] I { get; set; }
            public List<int> AJ { get; set; }
            public double[] S { get; set; }
            public double[] F { get; set; }
            public double[] D { get; set; }
            public double[][] C { get; set; }
            public List<int>[] SJ { get; set; }
            public string FullName { get; set; }
            public string Name { get; set; }

            public static Instance Read(string file, bool c_by_d)
            {
                System.IO.FileInfo fi = new System.IO.FileInfo(file);
                System.IO.StreamReader sr = new System.IO.StreamReader(file);
                int[] nums = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(s => int.Parse(s)).ToArray();
                Instance instance = new Instance
                {
                    J = Enumerable.Range(0, nums[0]).ToArray(),
                    I = Enumerable.Range(0, nums[1]).ToArray(),
                    FullName = fi.FullName,
                    Name = fi.Name
                };
                instance.AJ = instance.J.ToList();
                instance.S = new double[instance.J.Length];
                instance.F = new double[instance.J.Length];
                foreach (int j in instance.J)
                {
                    double[] vals = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(double.Parse).ToArray();
                    instance.S[j] = vals[0];
                    instance.F[j] = vals[1];
                }

                instance.D = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(double.Parse).ToArray();
                instance.C = new double[instance.J.Length][];
                foreach (int j in instance.J)
                {
                    instance.C[j] = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(double.Parse).ToArray();
                    if (c_by_d)
                    {
                        foreach (int i in instance.I)
                        {
                            instance.C[j][i] /= instance.D[i];
                        }
                    }
                }

                return instance;
            }

            public List<int> GetOJ(double[] facility_frequencies)
            {
                if (facility_frequencies == null)
                    return AJ.OrderBy(i => S[i] / F[i]).ToList();
                return AJ.OrderBy(i => facility_frequencies[i]).ToList();
            }

            internal void ResetAJ()
            {
                AJ = J.ToList();
            }

            public static Instance GenerateCST(int facilities, int customers, double ratio, string name, Random rnd = null)
            {
                if (rnd == null)
                    rnd = new Random();
                Instance instance = new Instance
                {
                    J = Enumerable.Range(0, facilities).ToArray(),
                    I = Enumerable.Range(0, customers).ToArray(),
                    FullName = null,
                    Name = name
                };
                instance.AJ = instance.J.ToList();
                instance.S = new double[instance.J.Length];
                instance.F = new double[instance.J.Length];
                instance.D = new double[instance.I.Length];
                foreach (int j in instance.J)
                {
                    instance.S[j] = rnd.Next(10, 160);
                    instance.F[j] = (int)(rnd.Next(0, 90) + rnd.Next(100, 110) * Math.Sqrt(instance.S[j]) + 0.5);
                }

                foreach (int i in instance.I)
                {
                    instance.D[i] = rnd.Next(5, 35);
                }

                double corr = (instance.D.Sum() / instance.S.Sum()) * ratio;
                foreach (int j in instance.J)
                    instance.S[j] = (int)(instance.S[j] * corr + 0.5);
                double[] cx = new double[customers], cy = new double[customers], fx = new double[facilities], fy = new double[facilities];
                foreach (int i in instance.I)
                {
                    cx[i] = rnd.NextDouble();
                    cy[i] = rnd.NextDouble();
                }

                foreach (int j in instance.J)
                {
                    fx[j] = rnd.NextDouble();
                    fy[j] = rnd.NextDouble();
                }

                instance.C = new double[instance.J.Length][];
                foreach (int j in instance.J)
                {
                    instance.C[j] = new double[customers];
                    foreach (int i in instance.I)
                    {
                        instance.C[j][i] = Math.Sqrt((fy[j] - cy[i]) * (fy[j] - cy[i]) + (fx[j] - cx[i]) * (fx[j] - cx[i])) * 10;
                    }
                }

                return instance;
            }
        }
    }

    public class SNI
    {
        public class Arc
        {
            public double r { get; set; }
            public double q { get; set; }
            public Node From { get; set; }
            public Node To { get; set; }
        }

        public class Node
        {
            public int Index { get; set; }
        }

        public class Scenario
        {
            public Node From { get; set; }
            public Node To { get; set; }
        }
    }

    public class ND
    {
        public class Instance
        {
            public int[] Nodes { get; set; }
            public Commodity[] Commodities { get; set; }
            public Arc[] A { get; set; }
            public List<Arc> AA { get; set; }
            public string FullName { get; set; }
            public string Name { get; set; }

            public static Instance ReadData(string file)
            {
                System.IO.FileInfo fi = new System.IO.FileInfo(file);
                System.IO.StreamReader sr = new System.IO.StreamReader(file);
                sr.ReadLine(); //first line is info
                int[] nums = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(s => int.Parse(s)).ToArray();
                int num_arc = nums[1];
                Instance instance = new Instance
                {
                    Nodes = Enumerable.Range(0, nums[0]).ToArray(),
                    Commodities = new Commodity[nums[2]],
                    A = new Arc[num_arc],
                    FullName = fi.FullName,
                    Name = fi.Name
                };
                for (int l = 0; l < num_arc; l++)
                {
                    double[] vals = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(double.Parse).ToArray();
                    int from = (int)(vals[0] - 1);
                    int to = (int)(vals[1] - 1);
                    double v = vals[2];
                    double c = vals[3];
                    double f = vals[4];
                    var arc = new Arc()
                    {
                        From = from,
                        To = to,
                        A = true,
                        E = true,
                        C = c,
                        F = f,
                        V = v,
                        Lind = l
                    };
                    instance.A[l] = arc;
                }

                instance.AA = instance.A.ToList();
                for (int k = 0; k < instance.Commodities.Length; k++)
                {
                    double[] vals = sr.ReadLine().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(double.Parse).ToArray();
                    instance.Commodities[k] = new Commodity()
                    {
                        From = (int)(vals[0] - 1),
                        To = (int)(vals[1] - 1),
                        D = vals[2],
                        I = k
                    };
                }

                return instance;
            }

            public List<Arc> GetOrderedArcs(double[] af)
            {
                double td = Commodities.Sum(k => k.D);
                if (af == null)
                    return AA.OrderBy(a => a.F + a.V * td).ToList();
                return AA.OrderBy(a => af[a.Lind]).ToList();
            }

            internal void ResetArcs()
            {
                AA = A.ToList();
            }
        }

        public class Commodity
        {
            public int From { get; set; }
            public int To { get; set; }
            public double D { get; set; }
            public int I { get; set; }

            public override string ToString()
            {
                return string.Format("{0}>{1}: {2} ", From, To, D);
            }
        }

        public class Arc
        {
            public int From { get; set; }
            public int To { get; set; }
            public int Lind { get; set; }
            public double F { get; set; }
            public double V { get; set; }
            public double C { get; set; }
            public bool A { get; set; }
            public bool E { get; set; }

            public override string ToString()
            {
                return string.Format("{0}>{1}: (f{2},v{3},c{4})", From, To, F, V, C);
            }
        }
    }

    public enum Termination
    {
        Time,
        Iteration,
        Gap,
        Optimal
    }

    [Flags]
    public enum CT
    {
        C = 1,
        MIS = 2,
        L1 = 4,
        L1R = 8,
        LI = 16,
        MW = 32,
        Lp = 64,
        CW = 128,
        RiemannLp = 256, // 黎曼L2范数（原有，保持向后兼容）
        RiemannL1 = 512, // 黎曼L1范数
        RiemannLI = 1024, // 黎曼L∞范数
        RiemannED = 2048, // 黎曼指数衰减割: M ← βM + gg', β=0.95
        RiemannSW = 4096, // 黎曼滑动窗口割: 仅保留最近W个梯度
        RiemannCC = 8192, // 黎曼条件数控制割: 特征值截断 λmax/λmin ≤ κ
        RiemannAD = 16384, // 黎曼自适应衰减割: β根据条件数动态调整
        RiemannNorm = 32768, // 黎曼归一化割: 对M做相关矩阵归一化后注入MPPro
        // ===== H-历史诱导割 (统一框架: w_i^(t) = w_i_base · (1 + α·(φ_i - 1))) =====
        // φ_i = sqrt(M[i,i]/λ) ≥ 1, 由 y 空间 RiemannianMetric 提供
        // α=0 或无历史 → 退化回 base 割
        HC = 65536, // 历史诱导 C  (Q3=β: w_i 加性从 0 起累 — α·(φ_i-1), w_0=1)
        HMIS = 131072, // 历史诱导 MIS (乘性: w_i_base=1 → w_i_base·(1+α·(φ_i-1)))
        HMW = 262144, // 历史诱导 MW  (乘性: 在 Bȳ-b 与 μ 上施加扰动)
        HCW = 524288, // 历史诱导 CW  (乘性: 在 B(ȳ-ŷ) 与 η̄-η̂-fᵀ(ȳ-ŷ) 上施加扰动)
        QRiemannNorm = 1048576, // 质量感知黎曼归一化割: 好割方向少惩罚, 弱割方向多惩罚
    }

    public enum ST
    {
        Single,
        Multi
    }

    public class ParameterSet
    {
        public int IMax { get; set; }
        public int HMax { get; set; }
        public int CPBMax { get; set; }
        public double Conv { get; set; }
        public double[] Iniy { get; set; }
        public double[] CY { get; set; }
        public CT CT { get; set; }
        public ST ST { get; set; }
        public SR SR { get; set; }
        public int p { get; set; }
        public bool CompInf { get; set; }
        public bool Slim { get; set; }
        public double Tlim { get; set; }
        public bool FCB { get; set; }
        public bool SIIO { get; set; }
        public bool AddNu { get; set; }
        public double W0 { get; set; }
        public bool ReOpt { get; set; }
        public bool ReSol { get; set; }
        public bool ExactLazyCheck { get; set; }
        public int NT { get; set; }
        public double GCW { get; set; }
        public double GSw { get; set; }
        public bool InPOC { get; set; }
        public double WFS { get; set; }
        public bool TauBased { get; set; }
        public Scale Scale { get; set; }
        public bool TSVI1 { get; set; }
        public bool TSVI2 { get; set; }
        public bool TSKP { get; set; }
        public bool TSPOC { get; set; }
        public bool PassFeas { get; set; }
        public bool FNorm { get; set; }
        public bool ComFeas { get; set; }
        public int SSize { get; set; }
        public bool PurgeLazy { get; set; }
        public double SSP { get; set; }
        public int RooNI { get; set; }
        public double RooG { get; set; }
        public int VR { get; set; }
        /// <summary>
        /// 黎曼投影模式: false=使用完整 G^{-1}, true=使用 diag(G)^{-1}.
        /// </summary>
        public bool DiagRiemann { get; set; }
        /// <summary>
        /// true 时从更新开始就只保存 G 的对角元素，不构造非对角外积项.
        /// </summary>
        public bool DirectDiagonalRiemann { get; set; }
        /// <summary>
        /// true 时将写入历史度量的割法向量单位化；false 时保留原始系数尺度.
        /// </summary>
        public bool NormalizeRiemannHistoryNormals { get; set; } = true;
        /// <summary>
        /// 黎曼度量矩阵正则化参数 λ: M = λI + Σ g_i g_i^T
        /// 默认 1.0; 减小到 0.01 可让历史梯度更快主导度量
        /// </summary>
        public double RiemannLambda { get; set; } = 1.0;
        /// <summary>
        /// 对角黎曼投影的条件数上限: max(w[i])/min(w[i]) <  =  MaxCond  ///默认 1 0 0 ; 更小的值更保守 ( 接近欧式 ) , 更大的值各向异性更强但可能不稳定 
        /// </summary>
        public double RiemannMaxCond { get; set; } = 100.0;
        /// <summary>
        /// 方案1: 效果加权强度
        ///   0   = 不加权 (原始黎曼割, 所有割方向等权抑制)
        ///   1.0 = 标准加权 (差割方向被强抑制, 好割方向被保留)
        ///   >1  = 强加权 (更激进地区分好割/差割)
        /// </summary>
        public double RiemannViolationScale { get; set; } = 0.0;
        /// <summary>
        /// H-历史诱导线性割的偏离强度 α.
        /// 公式: w_i^(t) = w_i_base · (1 + α · (φ_i - 1))
        ///       其中 φ_i = sqrt(M[i,i] / λ) ≥ 1 (M 为 y 空间 RiemannianMetric)
        /// α=0 → 退化回 base 割; α>0 → 历史过度使用方向被相对放大 → 候选证书深度变化
        /// 仅对 HC/HMIS/HMW/HCW 生效, 默认 1.0.
        /// </summary>
        public double RiemannAlpha { get; set; } = 1.0;
        /// <summary>
        /// 切平面 (Cutting Plane) 模式开关.
        /// true  → 主问题以连续LP松弛求解, 显式循环加割直到无违反 (经典 Kelley CP).
        /// false → 默认 Branch-and-Benders-Cut (lazy/user-cut callback).
        /// </summary>
        public bool UseCP { get; set; } = false;
        /// <summary>CP 模式下最大迭代轮数 (每轮 = 一次 LP + 一次分离). 默认 200.</summary>
        public int CPMaxIter { get; set; } = 200;
        /// <summary>CP 模式下 LP 下界相对改进阈值, 连续 CPStallIter 轮低于此即停止.</summary>
        public double CPTol { get; set; } = 1e-6;
        /// <summary>CP 模式下连续多少轮改进 <CPTol 即停止.  默认 3 .</summary>
        public int CPStallIter { get; set; } = 3;
        /// <summary>CP 模式是否打印每轮详细信息 (LB / cuts / time).</summary>
        public bool CPVerbose { get; set; } = false;
    }

    public enum Scale
    {
        None,
        Max,
        Mean,
        YfMean,
    }

    [Flags]
    public enum SR
    {
        Generic = 0,
        GPL = 1,
        GPC = 2,
        GPS = 4,
        GP = GPL | GPC | GPS,
        PrS = 8,
        PrLS = 16,
        Su = 32,
        RP = 64
    }

    public class Cplx : Cplex
    {
        public double GetTime()
        {
            return base.GetCplexTime();
        }

        public void Clear(bool dispose = true)
        {
            if (this != null)
            {
                ClearModel();
                End();
                if (dispose)
                    Dispose();
            }
        }

        public Cplx(bool turn_off_output = true, bool mip = false)
        {
            if (turn_off_output)
            {
                this.SetOut(null);
                this.SetWarning(null);
            }

            if (mip)
            {
                SetParam(Cplex.Param.Preprocessing.Reduce, 0);
                SetParam(Cplex.Param.Preprocessing.Dependency, 0);
                SetParam(Cplex.Param.Preprocessing.Presolve, false);
                SetParam(Cplex.Param.Preprocessing.BoundStrength, 0);
                SetParam(Cplex.Param.Preprocessing.CoeffReduce, 0);
                SetParam(Cplex.Param.MIP.Strategy.FPHeur, -1);
                SetParam(Cplex.Param.MIP.Strategy.Probe, -1);
                SetParam(Cplex.Param.MIP.Strategy.Search, 1);
                SetParam(Cplex.Param.Threads, 1);
            }
        }

        public static bool CheckVersion(out string message)
        {
            try
            {
                Cplx cplex = new Cplx();
            }
            catch (System.Exception ex)
            {
                message = ex.Message;
                return false;
            }

            message = string.Empty;
            return true;
        }
    }

    public static class Tools
    {
        public static double[] Times(this double[] x, double factor)
        {
            if (x == null)
                throw new System.ArgumentNullException();
            return x.Select(r => r * factor).ToArray();
        }

        public static List<int> IndG(this double[] x, double threshold)
        {
            if (x == null)
                throw new System.ArgumentNullException();
            List<int> g = new List<int>();
            for (int i = 0; i < x.Length; i++)
            {
                if (x[i] > threshold)
                    g.Add(i);
            }

            return g;
        }

        public static List<int> IndLe(this double[] x, double threshold)
        {
            if (x == null)
                throw new System.ArgumentNullException();
            List<int> l = new List<int>();
            for (int i = 0; i < x.Length; i++)
            {
                if (x[i] <= threshold)
                    l.Add(i);
            }

            return l;
        }

        public static List<int> Sample(this double[] cumulative_probs, int size, Random rnd)
        {
            if (size >= cumulative_probs.Length)
                return null;
            List<int> sample = new List<int>();
            while (sample.Count < size)
            {
                double pr = rnd.NextDouble();
                for (int k = 0; k < cumulative_probs.Length; k++)
                {
                    if (cumulative_probs[k] > pr)
                    {
                        if (!sample.Contains(k))
                            sample.Add(k);
                        break;
                    }
                }
            }

            return sample;
        }

        public static double[] Times(this double[] x, double[] y)
        {
            if (x == null || y == null)
                throw new System.ArgumentNullException();
            double[] p = new double[Math.Max(x.Length, y.Length)];
            for (int i = 0; i < p.Length; i++)
                p[i] = x[i] * y[i];
            return p;
        }

        public static double Prod(this double[] x, double[] y)
        {
            if (x == null || y == null)
                throw new System.ArgumentNullException();
            double p = 0;
            for (int i = 0; i < x.Length; i++)
                p += x[i] * y[i];
            return p;
        }

        public static bool IsGP(this SR sr)
        {
            return (sr & SR.GP) != 0;
        }

        // ===================== H-历史诱导割辅助 =====================
        /// <summary>是否为 H-历史诱导线性 pseudonorm 割 (HC/HMIS/HMW/HCW).</summary>
        public static bool IsHistoryLinear(this CT c)
        {
            return c == CT.HC || c == CT.HMIS || c == CT.HMW || c == CT.HCW;
        }

        /// <summary>将 H-历史割映射回它的 base 割 (用于路由分离逻辑).</summary>
        /// <remarks>
        /// 注意 HC → MIS (而非 C): Q3=β 要求 w_i 加性从 0 起累加, 必须走 MIS 的归一化框架
        /// 才能把 α·(φ_i-1) 插入对偶 LP. 当 t=0 (无历史) 时 w_i=0, 归一化等价于 π₀=1, 与 C 一致.
        /// </remarks>
        public static CT BaseLinear(this CT c)
        {
            if (c == CT.HC)
                return CT.MIS;
            if (c == CT.HMIS)
                return CT.MIS;
            if (c == CT.HMW)
                return CT.MW;
            if (c == CT.HCW)
                return CT.CW;
            return c;
        }

        public static bool Projective(this CT c)
        {
            // H-割沿用 base 割的 projective 性 (HMW/HCW projective, HC/HMIS 不 projective)
            if (c.IsHistoryLinear())
                c = c.BaseLinear();
            return c == CT.CW || c == CT.MW || c == CT.L1R || c == CT.L1 || c == CT.LI || c == CT.Lp || c == CT.RiemannLp || c == CT.RiemannED || c == CT.RiemannSW || c == CT.RiemannCC || c == CT.RiemannAD || c == CT.RiemannNorm || c == CT.QRiemannNorm;
        }

        public static void GetPQ(this CT c, out int p, out int q)
        {
            if (c.IsHistoryLinear())
                c = c.BaseLinear();
            if (c == CT.L1)
            {
                p = 1;
                q = int.MaxValue;
            }
            else if (c == CT.LI)
            {
                p = int.MaxValue;
                q = 1;
            }
            else if (c == CT.Lp || c == CT.RiemannLp || c == CT.RiemannED || c == CT.RiemannSW || c == CT.RiemannCC || c == CT.RiemannAD || c == CT.RiemannNorm || c == CT.QRiemannNorm)
            {
                p = 2;
                q = 2;
            }
            else if (c == CT.C)
            {
                p = 0;
                q = 0;
            }
            else
            {
                p = -1;
                q = -1;
            }
        }

        public static bool Lp(this CT c, bool lr = false)
        {
            if (c.IsHistoryLinear())
                c = c.BaseLinear();
            return c == CT.L1 || c == CT.LI || c == CT.Lp || c == CT.RiemannLp || c == CT.RiemannED || c == CT.RiemannSW || c == CT.RiemannCC || c == CT.RiemannAD || c == CT.RiemannNorm || c == CT.QRiemannNorm || (lr && c == CT.L1R);
        }

        public static bool LineSearchable(this CT c)
        {
            if (c.IsHistoryLinear())
                c = c.BaseLinear();
            return c == CT.CW || c == CT.MW || c == CT.L1R;
        }

        public static bool IsEqual(this double[] x, double[] y, double threshold)
        {
            for (int i = 0; i < x.Length; i++)
            {
                if (Math.Abs(x[i] - y[i]) > threshold)
                    return false;
            }

            return true;
        }

        public static double[] GenerateStandardNormal(double r1, double r2)
        {
            double sqln = Math.Sqrt(-2 * Math.Log(r1));
            double piv = 2 * Math.PI * r2;
            return new[]
            {
                sqln * Math.Cos(piv),
                sqln * Math.Sin(piv)
            };
        }

        public static double[] GenerateStandardNormal(this Random rnd, int n)
        {
            double[] rnm = new double[n];
            double sqln, piv;
            for (int j = 0; j < (n + 1) / 2; j++)
            {
                sqln = Math.Sqrt(-2 * Math.Log(rnd.NextDouble()));
                piv = 2 * Math.PI * rnd.NextDouble();
                rnm[j * 2] = sqln * Math.Cos(piv);
                if (n > j * 2 + 1)
                    rnm[j * 2 + 1] = sqln * Math.Sin(piv);
            }

            return rnm;
        }
    }

    /// <summary>
    /// H-历史诱导割运行时上下文 (线程局部).
    /// 由 BBC.Solve 在每次分离前设置 (Metric/Alpha), 由 Utilities_Core.cs 中的对偶 LP 归一化构造点
    /// 通过 GetMultiplier(coefIndex) 读取偏离倍数; 对偶 LP 构造完毕后 Clear.
    /// </summary>
    public static class HCutContext
    {
        [ThreadStatic]
        private static object _metric; // Generic.Benders.RiemannianMetric (避开 partial 引用循环)
        [ThreadStatic]
        private static double _alpha;
        [ThreadStatic]
        private static CT _activeCT;
        [ThreadStatic]
        private static double _maxDiag; // 缓存 max_i M[i,i], 避免重复计算
        [ThreadStatic]
        private static double _avgDiag;
        [ThreadStatic]
        private static int _dim;
        [ThreadStatic]
        private static double _lambda;
        [ThreadStatic]
        private static bool _initialized;
        /// <summary>
        /// 设置当前线程的 H-割上下文. 由 BBC.Separate 在调用 SP.Separate 前调用.
        /// 若 ct 不是 H-割或 metric 为 null, 自动 Clear.
        /// </summary>
        public static void Set(CT ct, object riemannMetric, double alpha, double lambda)
        {
            if (!ct.IsHistoryLinear() || riemannMetric == null)
            {
                Clear();
                return;
            }

            _metric = riemannMetric;
            _alpha = alpha;
            _activeCT = ct;
            _lambda = lambda > 0 ? lambda : 1.0;
            _initialized = true;
            // 缓存 metric 维度 + max diagonal (通过反射 / 动态调用, 避免 partial 引用)
            var t = riemannMetric.GetType();
            var miDim = t.GetMethod("GetDimension");
            var miM = t.GetMethod("GetM");
            _dim = (int)miDim.Invoke(riemannMetric, null);
            _maxDiag = 0;
            _avgDiag = 0;
            for (int i = 0; i < _dim; i++)
            {
                double d = (double)miM.Invoke(riemannMetric, new object[] { i, i });
                if (d > _maxDiag)
                    _maxDiag = d;
                _avgDiag += d;
            }

            if (_dim > 0)
                _avgDiag /= _dim;
        }

        public static void Clear()
        {
            _metric = null;
            _alpha = 0;
            _activeCT = 0;
            _initialized = false;
        }

        public static bool IsActive => _initialized && _metric != null;
        public static CT ActiveCT => _activeCT;
        public static double Alpha => _alpha;

        /// <summary>
        /// 读取坐标 coefIndex 处的 M 对角值 (1+i 索引, 0 对应 E/π₀, i≥1 对应第 i 个 y 维).
        /// 若 coefIndex 越界则取 mod (兼容 m ≠ n 的情形).
        /// </summary>
        private static double GetDiag(int coefIndex)
        {
            if (!_initialized || _metric == null || _dim <= 0)
                return _lambda;
            int idx = ((coefIndex % _dim) + _dim) % _dim;
            var t = _metric.GetType();
            var miM = t.GetMethod("GetM");
            return (double)miM.Invoke(_metric, new object[] { idx, idx });
        }

        /// <summary>
        /// 计算坐标 coefIndex 处的偏离倍数 (用于 HMIS/HMW/HCW 的乘性扰动).
        /// 返回: 1 + α · (φ_i - 1), 其中 φ_i = sqrt(M[idx,idx] / λ) ≥ 1.
        /// 无历史 / α=0 时返回 1.0.
        /// coefIndex=0 对应 w_0 (π₀), coefIndex=1..m 对应 w_i.
        /// </summary>
        public static double GetMultiplier(int coefIndex)
        {
            if (!IsActive)
                return 1.0;
            double score = GetHistoryScore(coefIndex);
            double cap = ReadDouble("DBD_HC_CAP", 3.0);
            return 1.0 + _alpha * cap * score;
        }

        /// <summary>
        /// 对可能带符号的线性归一化系数施加历史偏离.
        /// 正系数放大；负系数向 0 收缩，避免历史倍率把负系数变得更负而反向奖励旧方向.
        /// </summary>
        public static double ApplySigned(double coefficient, int coefIndex)
        {
            if (!IsActive || Math.Abs(coefficient) <= 1e-15)
                return coefficient;
            double multiplier = GetMultiplier(coefIndex);
            if (multiplier <= 1e-12)
                return coefficient;
            return coefficient >= 0.0 ? coefficient * multiplier : coefficient / multiplier;
        }

        /// <summary>
        /// 计算坐标 coefIndex 处的加性偏离量 (用于 HC: 从 w_i=0 出发累加历史).
        /// 返回: α · (φ_i - 1), φ_i 含义同 GetMultiplier.
        /// 无历史时返回 0 (退化回 C 割).
        /// </summary>
        public static double GetAdditive(int coefIndex)
        {
            if (!IsActive)
                return 0.0;
            double score = GetHistoryScore(coefIndex);
            if (score <= 0.0)
                return 0.0;
            double cap = ReadDouble("DBD_HC_CAP", 3.0);
            double floor = ReadDouble("DBD_HC_FLOOR", 1e-4);
            return Math.Max(floor, _alpha * cap * score);
        }

        private static double GetHistoryScore(int coefIndex)
        {
            if (!IsActive || _alpha <= 0.0)
                return 0.0;
            if (_maxDiag <= _lambda * (1.0 + 1e-10))
                return 0.0;
            string mode = Environment.GetEnvironmentVariable("DBD_HC_MODE");
            mode = string.IsNullOrWhiteSpace(mode) ? "bounded-log" : mode.Trim().ToLowerInvariant();
            double d = Math.Max(GetDiag(coefIndex), _lambda);
            if (mode == "raw")
            {
                double phi = Math.Sqrt(d / _lambda);
                return Math.Max(0.0, phi - 1.0);
            }

            if (mode == "relative")
            {
                double baseline = Math.Max(_avgDiag, _lambda);
                double rel = Math.Sqrt(d / baseline);
                return Math.Max(0.0, Math.Min(1.0, rel - 1.0));
            }

            double maxLog = Math.Log(Math.Max(_maxDiag, _lambda) / _lambda);
            if (maxLog <= 1e-12)
                return 0.0;
            double score = Math.Log(d / _lambda) / maxLog;
            if (double.IsNaN(score) || double.IsInfinity(score))
                return 0.0;
            return Math.Max(0.0, Math.Min(1.0, score));
        }

        private static double ReadDouble(string name, double fallback)
        {
            string value = Environment.GetEnvironmentVariable(name);
            if (string.IsNullOrWhiteSpace(value))
                return fallback;
            return double.TryParse(value, out double parsed) ? parsed : fallback;
        }
    }

    public class Mat
    {
        public int RowCount { get; private set; }
        public int ColCount { get; private set; }
        public Vec[] Rows { get; private set; }
        public Vec[] Columns { get; private set; }

        public Mat(int rows, int cols)
        {
            RowCount = rows;
            ColCount = cols;
            Rows = new Vec[rows];
            Columns = new Vec[cols];
        }

        public void Add(int row, int column, double value)
        {
            if (Rows[row] == null)
                Rows[row] = new Vec();
            Rows[row].Add(column, value);
            if (Columns[column] == null)
                Columns[column] = new Vec();
            Columns[column].Add(row, value);
        }

        internal void SetRow(int row, double[] values)
        {
            if (Rows[row] == null)
                Rows[row] = new Vec();
            else
                Rows[row].Clear();
            for (int i = 0; i < ColCount; i++)
            {
                if (values[i] != 0)
                {
                    Add(row, i, values[i]);
                }
            }
        }

        internal void SetRow(int row, double value)
        {
            if (Rows[row] == null)
                Rows[row] = new Vec();
            else
                Rows[row].Clear();
            for (int i = 0; i < ColCount; i++)
                Add(row, i, value);
        }
    }

    public class Vec
    {
        public List<int> NonZeroEntries { get; set; }
        public List<double> Values { get; set; }

        public Vec()
        {
            NonZeroEntries = new List<int>();
            Values = new List<double>();
        }

        public void Add(int index, double value)
        {
            NonZeroEntries.Add(index);
            Values.Add(value);
        }

        public void Clear()
        {
            NonZeroEntries.Clear();
            Values.Clear();
        }
    }
}
