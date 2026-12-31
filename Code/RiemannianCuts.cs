// History updates, cut distances and Riemannian projection.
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
        public partial class Benders
        {
            public class RiemannianMetric
            {
                protected double[, ] M;
#if COMPACT_DIAGONAL
                protected double[] storedDiagonal;
#endif
                protected int dimension;
                protected double lambda;
                public int UpdateCount = 0;
                public double MaxCondition = 100.0; // 对角模式的条件数上限
                public bool DiagonalOnly { get; set; } = false;
                public bool StoreDiagonalOnly { get; set; } = false;
                public bool NormalizeHistoryNormals { get; set; } = true;
                // === 方案1: 效果加权参数 ===
                // violationScale: 控制violation加权的强度
                //   = 0 → 不加权(退化为原始黎曼割)
                //   = 1 → 标准加权(差割权重高,好割权重低)
                //   > 1 → 强加权(更激进地抑制差割方向)
                public double ViolationScale { get; set; } = 0.0; // 默认不加权,兼容现有行为

                private double _avgViolation = 0; // 历史平均violation,用于归一化
                private int _violationCount = 0;
#if COMPACT_DIAGONAL
                public RiemannianMetric(int dim, double regularization = 1.0, bool diagonalStorage = false)
#else
                public RiemannianMetric(int dim, double regularization = 1.0)
#endif
                {
                    dimension = dim;
                    // Keep the implementation consistent with G^(1) = I in the manuscript.
                    lambda = 1.0;
#if COMPACT_DIAGONAL
                    StoreDiagonalOnly = diagonalStorage;
                    if (diagonalStorage)
                        storedDiagonal = Enumerable.Repeat(lambda, dim).ToArray();
                    else
                    {
                        M = new double[dim, dim];
                        for (int i = 0; i < dim; i++)
                            M[i, i] = lambda;
                    }
#else
                    M = new double[dim, dim];
                    for (int i = 0; i < dim; i++)
                        M[i, i] = lambda;
#endif
                }

                /// <summary>
                /// 原始Update(向后兼容): 所有割权重相等
                /// </summary>
                public virtual void Update(CInf ci)
                {
                    Update(ci, -1.0);
                }

                /// <summary>
                /// 方案1: 效果加权Update
                /// violation > 0 时, 用反效果加权: 差割(低violation)权重高→方向被强抑制
                ///                              好割(高violation)权重低→方向被保留
                /// </summary>
                public virtual void Update(CInf ci, double violation)
                {
                    UpdateBatch(new List<CInf> { ci }, new List<double> { violation });
                }

                public virtual void UpdateBatch(IReadOnlyList<CInf> cuts, IReadOnlyList<double> violations)
                {
                    if (cuts == null || cuts.Count == 0)
                        return;
                    for (int k = 0; k < cuts.Count; k++)
                    {
                        if (!TryBuildHistoryNormal(cuts[k], out double[] g, out double rawNorm))
                            continue;
                        double violation = violations != null && k < violations.Count ? violations[k] : -1.0;
                        AddOuterProduct(g, ComputeViolationWeight(violation / rawNorm));
                        UpdateCount++;
                    }
                }

                protected bool TryBuildHistoryNormal(CInf ci, out double[] g, out double rawNorm)
                {
                    g = null;
                    rawNorm = 0.0;
                    if (ci == null || ci.Y == null || ci.Y.Length + 1 != dimension)
                        return false;
                    g = new double[dimension];
                    g[0] = ci.E;
                    for (int i = 0; i < ci.Y.Length; i++)
                        g[i + 1] = ci.Y[i];
                    double norm2 = 0.0;
                    for (int i = 0; i < dimension; i++)
                        norm2 += g[i] * g[i];
                    if (norm2 <= 1e-24)
                        return false;
                    rawNorm = Math.Sqrt(norm2);
                    if (NormalizeHistoryNormals)
                    {
                        for (int i = 0; i < dimension; i++)
                            g[i] /= rawNorm;
                    }

                    return true;
                }

                protected void AddOuterProduct(double[] unitNormal, double weight)
                {
                    if (StoreDiagonalOnly)
                    {
                        for (int i = 0; i < dimension; i++)
#if COMPACT_DIAGONAL
                            if (storedDiagonal != null)
                                storedDiagonal[i] += weight * unitNormal[i] * unitNormal[i];
                            else
                                M[i, i] += weight * unitNormal[i] * unitNormal[i];
#else
                            M[i, i] += weight * unitNormal[i] * unitNormal[i];
#endif
                    }
                    else
                    {
                        for (int i = 0; i < dimension; i++)
                            for (int j = 0; j < dimension; j++)
                                M[i, j] += weight * unitNormal[i] * unitNormal[j];
                    }
                }

                public double[] GetDiagonal(int count)
                {
                    int n = Math.Min(count, dimension);
                    double[] diag = new double[n];
                    for (int i = 0; i < n; i++)
#if COMPACT_DIAGONAL
                        diag[i] = GetM(i, i);
#else
                        diag[i] = M[i, i];
#endif
                    return diag;
                }

                /// <summary>
                /// 计算效果加权权重 (方案1核心)
                /// violation高(好割) → weight小 → 方向不被M抑制
                /// violation低(差割) → weight大 → 方向被M强抑制
                /// ViolationScale=0 时返回1.0 (退化为原始黎曼割)
                /// </summary>
                protected double ComputeViolationWeight(double violation)
                {
                    if (ViolationScale <= 0 || violation <= 0)
                        return 1.0;
                    _violationCount++;
                    _avgViolation += (violation - _avgViolation) / _violationCount;
                    double normViol = _avgViolation > 1e-15 ? violation / _avgViolation : 1.0;
                    return 1.0 / (1.0 + ViolationScale * normViol);
                }

                public double ComputeNormSquared(double[] vector)
                {
                    if (vector == null || vector.Length != dimension)
                        return 0;
                    double result = 0;
                    double[] Mv = ComputeMv(vector);
                    for (int i = 0; i < dimension; i++)
                        result += vector[i] * Mv[i];
                    return result;
                }

                public double[] ComputeMv(double[] vector)
                {
                    if (vector == null || vector.Length != dimension)
                        return new double[dimension];
                    double[] Mv = new double[dimension];
                    if (DiagonalOnly)
                    {
                        for (int i = 0; i < dimension; i++)
#if COMPACT_DIAGONAL
                            Mv[i] = GetM(i, i) * vector[i];
#else
                            Mv[i] = M[i, i] * vector[i];
#endif
                    }
                    else
                    {
                        for (int i = 0; i < dimension; i++)
                            for (int j = 0; j < dimension; j++)
#if COMPACT_DIAGONAL
                                Mv[i] += GetM(i, j) * vector[j];
#else
                                Mv[i] += M[i, j] * vector[j];
#endif
                    }

                    return Mv;
                }

                public int GetDimension()
                {
                    return dimension;
                }

                /// <summary>
                /// 获取度量矩阵M的元素M[i,j]
                /// </summary>
                public double GetM(int i, int j)
                {
#if COMPACT_DIAGONAL
                    return storedDiagonal != null ? (i == j ? storedDiagonal[i] : 0.0) : M[i, j];
#else
                    return M[i, j];
#endif
                }

                /// <summary>正则化参数 λ (M = λI + Σ g_t g_tᵀ 的初始对角值).</summary>
                public double GetLambda()
                {
                    return lambda;
                }

                public virtual void Decay(double beta)
                {
                    if (beta <= 0.0 || beta >= 1.0)
                        return;
#if COMPACT_DIAGONAL
                    if (storedDiagonal != null)
                    {
                        for (int i = 0; i < dimension; i++)
                        {
                            storedDiagonal[i] *= beta;
                            storedDiagonal[i] += lambda * (1.0 - beta);
                        }

                        return;
                    }

#endif
                    for (int i = 0; i < dimension; i++)
                    {
                        if (StoreDiagonalOnly)
                            M[i, i] *= beta;
                        else
                            for (int j = 0; j < dimension; j++)
                                M[i, j] *= beta;
                        M[i, i] += lambda * (1.0 - beta);
                    }
                }

                public void Reset()
                {
#if COMPACT_DIAGONAL
                    if (storedDiagonal != null)
                        storedDiagonal = Enumerable.Repeat(lambda, dimension).ToArray();
                    else
                    {
                        M = new double[dimension, dimension];
                        for (int i = 0; i < dimension; i++)
                            M[i, i] = lambda;
                    }

#else
                    M = new double[dimension, dimension];
                    for (int i = 0; i < dimension; i++)
                        M[i, i] = lambda;
#endif
                    UpdateCount = 0;
                    _avgViolation = 0;
                    _violationCount = 0;
                }
            }

            /// <summary>
            /// 质量感知黎曼度量 (QRNm): 根据候选割的相对违反量调整历史惩罚.
            /// 大违反量通常代表当前点上更强的割, 其方向少惩罚; 小违反量方向多惩罚.
            /// 环境变量:
            /// DBD_QRNM_BETA   ∈ (0,1): 度量遗忘系数, 默认 0.98
            /// DBD_QRNM_WMIN/WMAX: 质量权重截断, 默认 0.5/1.5
            /// DBD_QRNM_SCALE: 权重曲率, 默认 0.5
            /// DBD_QRNM_EMA: 平均违反量 EMA 系数, 默认 0.2
            /// DBD_QRNM_UPDATE=raw|normalized: 是否用单位法向量更新, 默认 normalized
            /// </summary>
            public class QualityAwareRiemannianMetric : RiemannianMetric
            {
                private double avgViolation = 0.0;
                private int qualityCount = 0;
                public QualityAwareRiemannianMetric(int dim, double regularization = 1.0) : base(dim, regularization)
                {
                }

                public override void Update(CInf ci)
                {
                    Update(ci, -1.0);
                }

                public override void Update(CInf ci, double violation)
                {
                    UpdateBatch(new List<CInf> { ci }, new List<double> { violation });
                }

                public override void UpdateBatch(IReadOnlyList<CInf> cuts, IReadOnlyList<double> violations)
                {
                    if (cuts == null || cuts.Count == 0)
                        return;
                    double beta = ReadEnvDoubleLocal("DBD_QRNM_BETA", 0.98);
                    if (beta > 0.0 && beta < 1.0)
                        Decay(beta);
                    for (int k = 0; k < cuts.Count; k++)
                    {
                        if (!TryBuildHistoryNormal(cuts[k], out double[] g, out double rawNorm))
                            continue;
                        double violation = violations != null && k < violations.Count ? violations[k] : -1.0;
                        AddOuterProduct(g, ComputeQualityWeight(violation));
                        UpdateCount++;
                    }
                }

                private double ComputeQualityWeight(double violation)
                {
                    if (violation <= 1e-15 || double.IsNaN(violation) || double.IsInfinity(violation))
                        return 1.0;
                    double ema = ReadEnvDoubleLocal("DBD_QRNM_EMA", 0.2);
                    if (ema <= 0.0 || ema > 1.0)
                        ema = 0.2;
                    if (qualityCount == 0)
                        avgViolation = violation;
                    else
                        avgViolation = (1.0 - ema) * avgViolation + ema * violation;
                    qualityCount++;
                    double ratio = avgViolation / Math.Max(violation, 1e-12);
                    double scale = ReadEnvDoubleLocal("DBD_QRNM_SCALE", 0.5);
                    if (scale <= 0.0)
                        scale = 1.0;
                    double weight = Math.Pow(Math.Max(ratio, 1e-12), scale);
                    double wMin = ReadEnvDoubleLocal("DBD_QRNM_WMIN", 0.5);
                    double wMax = ReadEnvDoubleLocal("DBD_QRNM_WMAX", 1.5);
                    if (wMin <= 0.0)
                        wMin = 0.5;
                    if (wMax < wMin)
                        wMax = wMin;
                    if (double.IsNaN(weight) || double.IsInfinity(weight))
                        return 1.0;
                    return Math.Max(wMin, Math.Min(wMax, weight));
                }

                private static double ReadEnvDoubleLocal(string name, double fallback)
                {
                    string value = Environment.GetEnvironmentVariable(name);
                    if (string.IsNullOrWhiteSpace(value))
                        return fallback;
                    return double.TryParse(value, out double parsed) ? parsed : fallback;
                }
            }

            /// <summary>
            /// 指数衰减 (RiemannED): M ← β·M + g·g', β=0.95
            /// 有效历史窗口 ≈ 1/(1-β) ≈ 20次更新
            /// </summary>
            public class ExponentialDecayMetric : RiemannianMetric
            {
                private double beta;
                public ExponentialDecayMetric(int dim, double decayFactor = 0.95, double regularization = 1.0) : base(dim, regularization)
                {
                    beta = decayFactor;
                }

                public override void Update(CInf ci)
                {
                    Update(ci, -1.0);
                }

                public override void Update(CInf ci, double violation)
                {
                    UpdateBatch(new List<CInf> { ci }, new List<double> { violation });
                }

                public override void UpdateBatch(IReadOnlyList<CInf> cuts, IReadOnlyList<double> violations)
                {
                    if (cuts == null || cuts.Count == 0)
                        return;
                    Decay(beta);
                    for (int k = 0; k < cuts.Count; k++)
                    {
                        if (!TryBuildHistoryNormal(cuts[k], out double[] g, out double rawNorm))
                            continue;
                        double violation = violations != null && k < violations.Count ? violations[k] : -1.0;
                        AddOuterProduct(g, ComputeViolationWeight(violation / rawNorm));
                        UpdateCount++;
                    }
                }
            }

            /// <summary>
            /// 滑动窗口 (RiemannSW): 仅保留最近W个梯度, 默认W=2*dim
            /// </summary>
            public class SlidingWindowMetric : RiemannianMetric
            {
                private int windowSize;
                private Queue<double[]> gradientHistory;
                public SlidingWindowMetric(int dim, int window = -1, double regularization = 1.0) : base(dim, regularization)
                {
                    windowSize = window > 0 ? window : 2 * dim;
                    gradientHistory = new Queue<double[]>();
                }

                public override void Update(CInf ci)
                {
                    Update(ci, -1.0);
                }

                public override void Update(CInf ci, double violation)
                {
                    int n = ci.Y.Length;
                    double[] g = new double[n + 1];
                    g[0] = ci.E;
                    for (int i = 0; i < n; i++)
                        g[i + 1] = ci.Y[i];
                    double weight = ComputeViolationWeight(violation);
                    // 存储加权后的梯度用于窗口移除
                    double[] wg = new double[dimension];
                    for (int i = 0; i < dimension; i++)
                        wg[i] = Math.Sqrt(weight) * g[i];
                    for (int i = 0; i < dimension; i++)
                        for (int j = 0; j < dimension; j++)
                            M[i, j] += weight * g[i] * g[j];
                    gradientHistory.Enqueue(wg);
                    if (gradientHistory.Count > windowSize)
                    {
                        double[] old = gradientHistory.Dequeue();
                        for (int i = 0; i < dimension; i++)
                            for (int j = 0; j < dimension; j++)
                                M[i, j] -= old[i] * old[j];
                        for (int i = 0; i < dimension; i++)
                            if (M[i, i] < lambda)
                                M[i, i] = lambda;
                    }

                    UpdateCount++;
                }
            }

            /// <summary>
            /// 条件数控制 (RiemannCC): 每frequency次更新做Jacobi特征分解,
            /// 截断特征值使 λmax/λmin ≤ κ
            /// </summary>
            public class ConditionControlledMetric : RiemannianMetric
            {
                private double kappa;
                private int eigFrequency;
                private int updatesSinceClamp = 0;
                public ConditionControlledMetric(int dim, double conditionNumber = 1000.0, int frequency = 5, double regularization = 1.0) : base(dim, regularization)
                {
                    kappa = conditionNumber;
                    eigFrequency = Math.Max(1, frequency);
                }

                public override void Update(CInf ci)
                {
                    base.Update(ci);
                    updatesSinceClamp++;
                    if (updatesSinceClamp >= eigFrequency)
                    {
                        ClampConditionNumber();
                        updatesSinceClamp = 0;
                    }
                }

                public override void Update(CInf ci, double violation)
                {
                    base.Update(ci, violation);
                    updatesSinceClamp++;
                    if (updatesSinceClamp >= eigFrequency)
                    {
                        ClampConditionNumber();
                        updatesSinceClamp = 0;
                    }
                }

                private void ClampConditionNumber()
                {
                    int n = dimension;
                    double[, ] A = new double[n, n];
                    for (int i = 0; i < n; i++)
                        for (int j = 0; j < n; j++)
                            A[i, j] = M[i, j];
                    double[] eig = new double[n];
                    double[, ] V = new double[n, n];
                    JacobiEigen(A, eig, V, n);
                    double eMin = double.MaxValue, eMax = double.MinValue;
                    for (int i = 0; i < n; i++)
                    {
                        if (eig[i] < 1e-15)
                            eig[i] = 1e-15;
                        if (eig[i] < eMin)
                            eMin = eig[i];
                        if (eig[i] > eMax)
                            eMax = eig[i];
                    }

                    if (eMax <= kappa * eMin)
                        return;
                    double newMin = eMax / kappa;
                    for (int i = 0; i < n; i++)
                        if (eig[i] < newMin)
                            eig[i] = newMin;
                    for (int i = 0; i < n; i++)
                        for (int j = i; j < n; j++)
                        {
                            double s = 0;
                            for (int k = 0; k < n; k++)
                                s += V[i, k] * eig[k] * V[j, k];
                            M[i, j] = s;
                            M[j, i] = s;
                        }
                }

                private static void JacobiEigen(double[, ] A, double[] eig, double[, ] V, int n)
                {
                    for (int i = 0; i < n; i++)
                        V[i, i] = 1.0;
                    for (int iter = 0; iter < 100 * n; iter++)
                    {
                        double mx = 0;
                        int p = 0, q = 1;
                        for (int i = 0; i < n; i++)
                            for (int j = i + 1; j < n; j++)
                            {
                                double a = Math.Abs(A[i, j]);
                                if (a > mx)
                                {
                                    mx = a;
                                    p = i;
                                    q = j;
                                }
                            }

                        if (mx < 1e-12)
                            break;
                        double d = A[p, p] - A[q, q];
                        double theta = Math.Abs(d) < 1e-30 ? Math.PI / 4.0 : 0.5 * Math.Atan2(2.0 * A[p, q], d);
                        double c = Math.Cos(theta), s = Math.Sin(theta);
                        double[] rP = new double[n], rQ = new double[n];
                        for (int i = 0; i < n; i++)
                        {
                            rP[i] = c * A[p, i] + s * A[q, i];
                            rQ[i] = -s * A[p, i] + c * A[q, i];
                        }

                        for (int i = 0; i < n; i++)
                        {
                            A[p, i] = rP[i];
                            A[i, p] = rP[i];
                            A[q, i] = rQ[i];
                            A[i, q] = rQ[i];
                        }

                        A[p, p] = c * rP[p] + s * rP[q];
                        A[q, q] = -s * rQ[p] + c * rQ[q];
                        A[p, q] = 0;
                        A[q, p] = 0;
                        for (int i = 0; i < n; i++)
                        {
                            double vp = V[i, p], vq = V[i, q];
                            V[i, p] = c * vp + s * vq;
                            V[i, q] = -s * vp + c * vq;
                        }
                    }

                    for (int i = 0; i < n; i++)
                        eig[i] = A[i, i];
                }
            }

            /// <summary>
            /// 自适应衰减 (RiemannAD): β = βmax * min(1, κ_target/κ_est)
            /// 条件数低时温和衰减, 条件数高时加速遗忘
            /// </summary>
            public class AdaptiveDecayMetric : RiemannianMetric
            {
                private double betaMax;
                private double kappaTarget;
                public AdaptiveDecayMetric(int dim, double maxDecay = 0.98, double targetCondition = 1e6, double regularization = 1.0) : base(dim, regularization)
                {
                    betaMax = maxDecay;
                    kappaTarget = targetCondition;
                }

                public override void Update(CInf ci)
                {
                    Update(ci, -1.0);
                }

                public override void Update(CInf ci, double violation)
                {
                    double diagMin = double.MaxValue, diagMax = double.MinValue;
                    for (int i = 0; i < dimension; i++)
                    {
                        double d = M[i, i];
                        if (d < diagMin)
                            diagMin = d;
                        if (d > diagMax)
                            diagMax = d;
                    }

                    double kappaEst = (diagMin > 1e-30) ? diagMax / diagMin : 1e15;
                    double beta = betaMax * Math.Min(1.0, kappaTarget / kappaEst);
                    if (beta < 0.5)
                        beta = 0.5;
                    for (int i = 0; i < dimension; i++)
                        for (int j = 0; j < dimension; j++)
                            M[i, j] *= beta;
                    double regComp = lambda * (1.0 - beta);
                    for (int i = 0; i < dimension; i++)
                        M[i, i] += regComp;
                    int n = ci.Y.Length;
                    double[] g = new double[n + 1];
                    g[0] = ci.E;
                    for (int i = 0; i < n; i++)
                        g[i + 1] = ci.Y[i];
                    double weight = ComputeViolationWeight(violation);
                    for (int i = 0; i < dimension; i++)
                        for (int j = 0; j < dimension; j++)
                            M[i, j] += weight * g[i] * g[j];
                    UpdateCount++;
                }
            }

            public class CInf
            {
                public double[] Y { get; set; }
                public double E { get; set; }
                public bool ContainsF { get; private set; }
                public double RHS { get; set; }

                public CInf(double e, double[] y, double rhs, bool includes_f)
                {
                    E = e;
                    Y = y;
                    RHS = rhs;
                    ContainsF = includes_f;
                }

                public double LHS(double[] y, double e)
                {
                    return e * E + y.Prod(Y);
                }

                public void RemoveF(double pi0, double[] f)
                {
                    if (ContainsF)
                    {
                        if (pi0 > 0 && f != null)
                            for (int j = 0; j < Y.Length; j++)
                                Y[j] += pi0 * f[j];
                        ContainsF = false;
                    }
                }

                public void IncludeF(double pi0, double[] f)
                {
                    if (!ContainsF)
                    {
                        if (pi0 > 0 && f != null)
                        {
                            for (int j = 0; j < Y.Length; j++)
                                Y[j] -= pi0 * f[j];
                        }

                        ContainsF = true;
                    }
                }

                public override string ToString()
                {
                    List<string> lhs = new List<string>();
                    if (E > 0)
                        lhs.Add(E == 1 ? "e" : string.Format("{0}*e", E));
                    for (int j = 0; j < Y.Length; j++)
                    {
                        double c = Math.Abs(Y[j]);
                        if (c <= 1e-8)
                            continue;
                        string s = "";
                        if (Y[j] < 0)
                            s = "-";
                        else if (lhs.Count > 0)
                            s = "+";
                        if (c == 1)
                            lhs.Add(string.Format("{0}y{1}", s, j));
                        else
                            lhs.Add(string.Format("{0}{1}y{2}", s, c, j));
                    }

                    return string.Format("{0} >= {1}", string.Join(" ", lhs), RHS);
                }

                public CInf Normalize()
                {
                    double norm = Math.Sqrt(E * E + Y.Sum(cj => cj * cj));
                    return new Benders.CInf(E / norm, Y.Times(1 / norm), RHS / norm, ContainsF);
                }

                public double DistanceTo(double[] y, double e, int p)
                {
                    double num = RHS - LHS(y, e);
                    if (p == int.MaxValue)
                        return num / Math.Max(Math.Abs(E), Y.Max(Math.Abs));
                    if (p == 2)
                        return num / Math.Sqrt(E * E + Y.Sum(_ => _ * _));
                    if (p == 1)
                        return num / (Math.Abs(E) + Y.Sum(Math.Abs));
                    if (p == 0)
                        return num / Math.Abs(E);
                    throw new NotImplementedException();
                }

                // ─── 静态日志控制（每次调用 DistanceToRiemannian 都记录一条） ───
                public static System.IO.StreamWriter _distLog = null;
                public static int _distLogCount = 0;
                public static object _distLogLock = new object ();
                public static System.IO.StreamWriter GetDistLog()
                {
                    if (_distLog == null)
                    {
                        string logFile = Environment.GetEnvironmentVariable("DBD_RIEMANN_LOG_FILE");
                        if (string.IsNullOrWhiteSpace(logFile))
                            logFile = string.Format("riemannian_distance_log_{0}.csv", System.Diagnostics.Process.GetCurrentProcess().Id);
                        var fs = new System.IO.FileStream(logFile, System.IO.FileMode.Create, System.IO.FileAccess.Write, System.IO.FileShare.ReadWrite);
                        _distLog = new System.IO.StreamWriter(fs);
                        _distLog.WriteLine("CallIndex,MetricUpdates,Violation," + "EuclideanNormSq,MahalNormSq," + "EuclideanDist,MahalDist," + "Ratio_Mahal_over_Euclid," + "E,GradNormEuclid," + "M_diag0,M_diag1,M_diag2," + "Original_NormRatio,NormType");
                        _distLog.Flush();
                    }

                    return _distLog;
                }

                /// <summary>
                /// 黎曼距离计算 - 支持L1, L2, L∞三种范数
                /// </summary>
                /// <param name = "y">当前解的y值</param>
                /// <param name = "e">当前解的e值</param>
                /// <param name = "metric">黎曼度量矩阵</param>
                /// <param name = "p">范数类型：1=L1, 2=L2, int.MaxValue=L∞</param>
                /// <returns>黎曼深度</returns>
                public double DistanceToRiemannian(double[] y, double e, RiemannianMetric metric, int p = 2)
                {
                    double num = RHS - LHS(y, e); // violation
                    // 构建梯度向量 g = [E, Y₁, Y₂, ..., Yₙ]
                    int n = Y.Length;
                    double[] gradient = new double[n + 1];
                    gradient[0] = E;
                    for (int i = 0; i < n; i++)
                        gradient[i + 1] = Y[i];
                    // 计算M变换后的向量: Mv = M * g
                    double[] Mv = metric.ComputeMv(gradient);
                    int dimension = metric.GetDimension();
                    // 计算变换后向量的范数
                    double mahalNorm = 0;
                    if (p == 1) // L1范数
                    {
                        // ||Mv||_1 = Σ|Mvᵢ|
                        for (int i = 0; i < dimension; i++)
                            mahalNorm += Math.Abs(Mv[i]);
                    }
                    else if (p == 2) // L2范数（欧几里得范数）
                    {
                        // ||g||²_M = g'Mg
                        double mahalSq = 0;
                        for (int i = 0; i < dimension; i++)
                            mahalSq += gradient[i] * Mv[i];
                        mahalNorm = Math.Sqrt(Math.Max(mahalSq, 0));
                    }
                    else if (p == int.MaxValue) // L∞范数
                    {
                        // ||Mv||_∞ = max|Mvᵢ|
                        for (int i = 0; i < dimension; i++)
                            mahalNorm = Math.Max(mahalNorm, Math.Abs(Mv[i]));
                    }
                    else
                    {
                        throw new NotImplementedException($"Riemann norm p={p} not supported");
                    }

                    // 计算欧式范数（用于对比）
                    double euclidSq = 0;
                    for (int i = 0; i < gradient.Length; i++)
                        euclidSq += gradient[i] * gradient[i];
                    double euclidNorm = Math.Sqrt(euclidSq);
                    // 计算深度
                    double mahalDist = mahalNorm > 1e-30 ? num / mahalNorm : 0;
                    double euclidDist = euclidNorm > 1e-30 ? num / euclidNorm : 0;
                    double ratio = euclidDist != 0 ? mahalDist / euclidDist : 0;
                    // 日志
                    if (!MechanismAudit.Enabled)
                        lock (_distLogLock)
                        {
                            var log = GetDistLog();
                            double[] diag = metric.GetDiagonal(3);
                            log.WriteLine(string.Format("{0},{1},{2:E6},{3:E6},{4:E6},{5:E6},{6:E6},{7:F6},{8:E6},{9:E6},{10:E6},{11:E6},{12:E6},{13:F6},{14}", _distLogCount, metric.UpdateCount, num, euclidSq, mahalNorm * mahalNorm, // 记录马氏范数的平方（近似）
 euclidDist, mahalDist, ratio, E, euclidNorm, diag.Length > 0 ? diag[0] : 0, diag.Length > 1 ? diag[1] : 0, diag.Length > 2 ? diag[2] : 0, euclidNorm > 0 ? mahalNorm / euclidNorm : 0, // 原始范数比值
 p)); // 记录使用的范数类型
                            if (_distLogCount % 50 == 0)
                                log.Flush();
                            _distLogCount++;
                        }

                    return mahalDist;
                }

                /// <summary>
                /// 黎曼距离计算 - 向后兼容的版本（默认L2）
                /// </summary>
                public double DistanceToRiemannian(double[] y, double e, RiemannianMetric metric)
                {
                    return DistanceToRiemannian(y, e, metric, 2);
                }

                /// <summary>
                /// 黎曼距离（聚合）- 与 GetAggregatedDistanceTo(p=2) 并列
                /// </summary>
                public static double GetAggregatedDistanceToRiemannian(CInf[] cis, double[] y, double[] e, RiemannianMetric metric, out double[] pi0s, out double[] nycs)
                {
                    int n = y.Length;
                    int K = e.Length;
                    double[] ycs = new double[n];
                    double[] ecs = new double[K];
                    double num = 0;
                    // 聚合信息（与原方法相同）
                    for (int k = 0; k < K; k++)
                    {
                        if (cis[k] == null)
                            continue;
                        num += cis[k].RHS - cis[k].LHS(y, e[k]);
                        ecs[k] = cis[k].E;
                        for (int j = 0; j < n; j++)
                            ycs[j] += cis[k].Y[j];
                    }

                    // 构建聚合梯度 [sum(E), Y₁,...,Yₙ]，维度 1+n，与度量矩阵一致
                    double eSum = ecs.Sum();
                    double[] gradient = new double[1 + n];
                    gradient[0] = eSum;
                    for (int j = 0; j < n; j++)
                        gradient[1 + j] = ycs[j];
                    // 计算马氏范数
                    double mahalSq = metric.ComputeNormSquared(gradient);
                    if (mahalSq <= 1e-10)
                    {
                        pi0s = ecs;
                        nycs = ycs;
                        return 0;
                    }

                    double nrm = Math.Sqrt(mahalSq);
                    pi0s = ecs.Times(1 / nrm);
                    nycs = ycs.Times(1 / nrm);
                    return num / nrm;
                }

                public static double GetAggregatedDistanceTo(CInf[] cis, double[] y, double[] e, int p, out double[] pi0s, out double[] nycs)
                {
                    int n = y.Length;
                    int K = e.Length;
                    double[] ycs = new double[n];
                    double[] ecs = new double[K];
                    double num = 0;
                    for (int k = 0; k < K; k++)
                    {
                        if (cis[k] == null)
                            continue;
                        num += cis[k].RHS - cis[k].LHS(y, e[k]);
                        ecs[k] = cis[k].E;
                        for (int j = 0; j < n; j++)
                            ycs[j] += cis[k].Y[j];
                    }

                    double nrm = 0;
                    if (p == 0)
                    {
                        pi0s = ecs;
                        nycs = ycs;
                        return num / ecs.Min();
                    }
                    else
                    {
                        if (p == int.MaxValue)
                            nrm = Math.Max(ecs.Max(), ycs.Max(Math.Abs));
                        else if (p == 2)
                            nrm = Math.Sqrt(ecs.Sum(_ => _ * _) + ycs.Sum(_ => _ * _));
                        else if (p == 1)
                            nrm = ecs.Sum() + ycs.Sum(Math.Abs);
                        else
                            throw new System.NotImplementedException();
                        pi0s = ecs.Times(1 / nrm);
                        nycs = ycs.Times(1 / nrm);
                        return num / nrm;
                    }
                }

                public IRange ToCut(IModeler cplex, INumVar[] y, INumVar e, double eb = 0)
                {
                    ILinearNumExpr cut = cplex.LinearNumExpr();
                    cut.AddTerm(E, e);
                    for (int j = 0; j < y.Length; j++)
                    {
                        if (Math.Abs(Y[j]) > 1e-10)
                            cut.AddTerm(Y[j], y[j]);
                    }

                    IRange constraint = cplex.Ge(cut, RHS - eb);
                    return constraint;
                }

                public static List<IRange> AggregateCuts(CInf[] cis, IModeler cplex, INumVar[] y, INumVar[] e)
                {
                    List<IRange> cuts = new List<IRange>();
                    ILinearNumExpr opt_cut = cplex.LinearNumExpr();
                    double[] y_coefs = new double[y.Length];
                    double rhs = 0;
                    bool all_feas = true;
                    for (int k = 0; k < e.Length; k++)
                    {
                        if (cis[k] == null)
                            continue;
                        if (cis[k].E == 0)
                            cuts.Add(cis[k].ToCut(cplex, y, e[k]));
                        else
                        {
                            all_feas = false;
                            opt_cut.AddTerm(1, e[k]);
                            rhs += cis[k].RHS / cis[k].E;
                            for (int j = 0; j < y.Length; j++)
                                y_coefs[j] += cis[k].Y[j] / cis[k].E;
                        }
                    }

                    if (!all_feas)
                    {
                        opt_cut.AddTerms(y_coefs, y);
                        cuts.Add(cplex.Ge(opt_cut, rhs));
                    }

                    return cuts;
                }

                internal CInf Clone()
                {
                    return new CInf(E, Y.ToArray(), RHS, ContainsF);
                }

                public void Scale(double scale, bool e = false)
                {
                    RHS /= scale;
                    Y = Y.Times(1 / scale);
                    if (e)
                        E /= scale;
                }

                public bool NE(CInf ci, bool normalize = false, double th = 1e-6)
                {
                    if (this.E == 0 && ci.E > 0)
                        return true;
                    if (this.E > 0 && ci.E == 0)
                        return true;
                    CInf[] cis = new CInf[]
                    {
                        this,
                        ci
                    };
                    for (int c = 0; c < 2; c++)
                    {
                        if ((normalize && cis[c].E != 1) || cis[c].E == 0)
                        {
                            double scale = cis[c].E == 0 ? cis[c].Y.Sum(Math.Abs) : cis[c].E;
                            cis[c] = cis[c].Clone();
                            cis[c].Scale(scale, true);
                        }
                    }

                    if (Math.Abs(cis[0].E - cis[1].E) > th)
                        return true;
                    if (Math.Abs(cis[0].RHS - cis[1].RHS) > th)
                        return true;
                    if (!cis[0].Y.IsEqual(cis[1].Y, th))
                        return true;
                    return false;
                }
            }
        }

        public class MPProRiemann : IDisposable
        {
            Instance instance;
            Cplx cplex;
            INumVar e_var; // e 变量
            INumVar e_dist; // ed = e - tie, 带下界0 (与MPPro一致!)
            INumVar[] y_vars; // y 变量
            INumVar[] d_vars; // d[j] = y[j] - tiy[j], 无界
            IRange de_constraint;
            IRange[] dy_constraints;
            IObjective objective;
            List<IRange> cuts;
            List<Benders.CInf> cis;
            bool isDiagonalOnly;
            int dim;
            double maxCondition;
#if FLACP_C
            double[] effectiveDiagonal;
            public double PointDistance(double[] originY, double originE, double[] trialY, double trialE)
#else
            double[, ] effectivePointMetric;
            double[] effectivePointDiagonal;
            bool projectionBox, projectionD;
            double projectionDenoise;
            public double PointDistance(double[] originY, double originE, double[] trialY, double trialE) => isDiagonalOnly ? ProjectionDistanceBounds.Distance(effectivePointDiagonal, originY, originE, trialY, trialE) : ProjectionDistanceBounds.Distance(effectivePointMetric, originY, originE, trialY, trialE);
            public double FeasiblePointDistance(double[] originY, double originE, double[] trialY, double cost)
#endif
            {
#if FLACP_C
                if (!isDiagonalOnly)
                    throw new InvalidOperationException("Diagonal ablation only.");
                return StopPolicy.Distance(effectiveDiagonal, originY, originE, trialY, trialE);
#else
                if (!double.IsFinite(cost))
                    return double.PositiveInfinity;
                foreach (double y in trialY)
                    if (!double.IsFinite(y) || y < 0 || (projectionBox && y > 1))
                        return double.PositiveInfinity;
                if (projectionD && instance.D != null)
                    for (int i = 0; i < instance.D.RowCount; i++)
                    {
                        var row = instance.D.Rows[i];
                        double lhs = 0, rhs = instance.d[i];
                        for (int t = 0; t < row.NonZeroEntries.Count; t++)
                        {
                            lhs += row.Values[t] * trialY[row.NonZeroEntries[t]];
                            rhs += projectionDenoise * row.Values[t];
                        }

                        if (lhs < rhs)
                            return double.PositiveInfinity;
                    }

                // The QP imposes e >= originE. Raising a feasible epigraph point is safe.
                return PointDistance(originY, originE, trialY, Math.Max(originE, cost));
#endif
            }

            public MPProRiemann(Instance instance, Benders.CInf ci, double[] tiy, double tie, Benders.RiemannianMetric metric, bool add_box, bool add_D, double denoise, bool normalize = false, bool diagonalOnly = false, double maxCond = 100.0)
            {
                this.instance = instance;
                this.isDiagonalOnly = diagonalOnly;
                this.maxCondition = maxCond;
#if !FLACP_C
                projectionBox = add_box;
                projectionD = add_D;
                projectionDenoise = denoise;
#endif
                cplex = new Cplx(true);
                int n = instance.BV.Length;
                dim = 1 + n;
                // === 变量结构与 MPPro(q=2) 完全一致 ===
                e_var = cplex.NumVar(double.MinValue, double.MaxValue, "e");
                e_dist = cplex.NumVar(0, double.MaxValue, "ed"); // ed >= 0, 与MPPro一致!
                y_vars = cplex.NumVarArray(n, 0, add_box ? 1 : double.MaxValue, Enumerable.Range(0, n).Select(j => "y." + j).ToArray());
                d_vars = cplex.NumVarArray(n, double.MinValue, double.MaxValue);
                // ed = e - tie (与MPPro完全一致)
                ILinearNumExpr de_expr = cplex.LinearNumExpr();
                de_expr.AddTerm(e_dist, 1);
                de_expr.AddTerm(e_var, -1);
                de_constraint = cplex.AddEq(de_expr, -tie);
                // d[j] = y[j] - tiy[j] (与MPPro完全一致)
                dy_constraints = new IRange[n];
                for (int j = 0; j < n; j++)
                {
                    ILinearNumExpr dy_expr = cplex.LinearNumExpr();
                    dy_expr.AddTerm(d_vars[j], 1);
                    dy_expr.AddTerm(y_vars[j], -1);
                    dy_constraints[j] = cplex.AddEq(dy_expr, -tiy[j]);
                }

                // === 目标函数: 加权 QP ===
                // 当 M=λI 时, w[i]=1 对所有i → 与 MPPro 完全相同!
                BuildObjective(metric);
                // 约束: 与 MPPro 一致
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
                            expr.AddTerm(y_vars[j], v);
                            constraint_fudge += denoise * v;
                        }

                        cplex.AddGe(expr, instance.d[i] + constraint_fudge);
                    }
                }

                IRange first_cut = ci.ToCut(cplex, y_vars, e_var, 0);
                cplex.Add(first_cut);
                cuts = new List<IRange>
                {
                    first_cut
                };
                cis = new List<Benders.CInf>
                {
                    ci.Clone()
                };
            }

            /// <summary>
            /// 构建/重建目标函数: min x'Qx  其中 x=[ed, d[0], ..., d[n-1]]
            /// Q 从度量矩阵 M 提取后做归一化、条件数截断、PSD 投影,
            /// 保证传给 CPLEX 的矩阵严格正定, 避免 Error 5002.
            /// 当 M=λI 时 Q=I → 与 MPPro 完全等价.
            /// </summary>
            private void BuildObjective(Benders.RiemannianMetric metric)
            {
                if (objective != null)
                    cplex.Remove(objective);
                int n = instance.BV.Length;
                // ── 1. 提取归一化对角权重 w[i] ──
                double minDiag = double.MaxValue;
                for (int i = 0; i < dim; i++)
                {
                    double mii = metric.GetM(i, i);
                    if (mii > 1e-15 && mii < minDiag)
                        minDiag = mii;
                }

                if (minDiag < 1e-15 || minDiag == double.MaxValue)
                    minDiag = 1.0;
                double[] w = new double[dim];
                for (int i = 0; i < dim; i++)
                {
                    w[i] = metric.GetM(i, i) / minDiag;
                    if (w[i] < 1e-15)
                        w[i] = 1.0;
                    if (w[i] > maxCondition)
                        w[i] = maxCondition;
                }

#if !COMPACT_DIAGONAL
                double[, ] pointMetric;
#endif
                if (isDiagonalOnly)
                {
#if COMPACT_DIAGONAL
                    effectivePointMetric = null;
                    effectivePointDiagonal = new double[dim];
#else
                    // The stored matrix is G; point displacements use G^{-1}.
                    pointMetric = new double[dim, dim];
#endif
                    for (int i = 0; i < dim; i++)
#if COMPACT_DIAGONAL
                        effectivePointDiagonal[i] = 1.0 / w[i];
                    IQuadNumExpr diagonalExpr = cplex.QuadNumExpr();
                    diagonalExpr.AddTerm(effectivePointDiagonal[0], e_dist, e_dist);
                    for (int j = 0; j < n; j++)
                        diagonalExpr.AddTerm(effectivePointDiagonal[j + 1], d_vars[j], d_vars[j]);
                    objective = cplex.AddMinimize(diagonalExpr);
                    return;
#else
                        pointMetric[i, i] = 1.0 / w[i];
#endif
                }
#if COMPACT_DIAGONAL

                double[, ] pointMetric;
#else
                else
#endif
                {
                    // Stabilize the full history matrix G before inversion.
                    double[, ] historyMetric = new double[dim, dim];
                    // 对角项
                    for (int i = 0; i < dim; i++)
                        historyMetric[i, i] = w[i];
                    // 交叉项: Q[i,j] = sqrt(w[i]*w[j]) * rij,  rij 截断到 [-0.95, 0.95]
                    for (int i = 0; i < dim; i++)
                    {
                        for (int j = i + 1; j < dim; j++)
                        {
                            double mij = metric.GetM(i, j);
                            double mii = metric.GetM(i, i);
                            double mjj = metric.GetM(j, j);
                            if (Math.Abs(mij) > 1e-15 && mii > 1e-15 && mjj > 1e-15)
                            {
                                double rij = mij / Math.Sqrt(mii * mjj);
                                if (rij > 0.95)
                                    rij = 0.95;
                                if (rij < -0.95)
                                    rij = -0.95;
                                double coeff = Math.Sqrt(w[i] * w[j]) * rij;
                                historyMetric[i, j] = coeff;
                                historyMetric[j, i] = coeff;
                            }
                        }
                    }

                    ProjectToPSD(historyMetric, dim);
                    pointMetric = InvertPositiveDefinite(historyMetric, dim);
                }

                // Build min d'G^{-1}d for x = [e_dist, d_vars[0], ..., d_vars[n-1]].
#if FLACP_C
                effectiveDiagonal = Enumerable.Range(0, dim).Select(i => pointMetric[i, i]).ToArray();
#else
                for (int i = 0; i < dim; i++)
                    for (int j = 0; j < dim; j++)
                        if (i != j && Math.Abs(pointMetric[i, j]) <= 1e-15)
                            pointMetric[i, j] = 0;
                // Keep only O(n) state for diagonal methods (important for many scenarios).
                effectivePointMetric = isDiagonalOnly ? null : pointMetric;
                effectivePointDiagonal = isDiagonalOnly ? Enumerable.Range(0, dim).Select(i => pointMetric[i, i]).ToArray() : null;
#endif
                IQuadNumExpr distExpr = cplex.QuadNumExpr();
                distExpr.AddTerm(pointMetric[0, 0], e_dist, e_dist);
                for (int j = 0; j < n; j++)
                    distExpr.AddTerm(pointMetric[j + 1, j + 1], d_vars[j], d_vars[j]);
                for (int j = 0; j < n; j++)
                    if (Math.Abs(pointMetric[0, j + 1]) > 1e-15)
                        distExpr.AddTerm(2.0 * pointMetric[0, j + 1], e_dist, d_vars[j]);
                for (int i = 0; i < n; i++)
                    for (int j = i + 1; j < n; j++)
                        if (Math.Abs(pointMetric[i + 1, j + 1]) > 1e-15)
                            distExpr.AddTerm(2.0 * pointMetric[i + 1, j + 1], d_vars[i], d_vars[j]);
                objective = cplex.AddMinimize(distExpr);
            }

            private static double[, ] InvertPositiveDefinite(double[, ] matrix, int n)
            {
                double[, ] work = new double[n, n];
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++)
                        work[i, j] = matrix[i, j];
                double[] eig = new double[n];
                double[, ] vectors = new double[n, n];
                JacobiEigenPSD(work, eig, vectors, n);
                double[, ] inverse = new double[n, n];
                for (int i = 0; i < n; i++)
                {
                    for (int j = i; j < n; j++)
                    {
                        double value = 0.0;
                        for (int k = 0; k < n; k++)
                            value += vectors[i, k] * (1.0 / Math.Max(eig[k], 1e-8)) * vectors[j, k];
                        inverse[i, j] = value;
                        inverse[j, i] = value;
                    }
                }

                return inverse;
            }

            /// <summary>
            /// 将矩阵 Q 就地投影到 PSD 锥:
            /// 1. Jacobi 特征分解  Q = V diag(λ) V'
            /// 2. 截断负特征值:    λ_i = max(λ_i, ε)   (ε = 1e-8)
            /// 3. 重构:           Q = V diag(λ') V'
            /// 保证结果严格正定.
            /// </summary>
            private static void ProjectToPSD(double[, ] Q, int n)
            {
                double eps = 1e-8;
                // 特征分解 (Jacobi)
                double[, ] A = new double[n, n];
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++)
                        A[i, j] = Q[i, j];
                double[] eig = new double[n];
                double[, ] V = new double[n, n];
                JacobiEigenPSD(A, eig, V, n);
                // 检查是否需要投影
                bool needsProjection = false;
                for (int i = 0; i < n; i++)
                {
                    if (eig[i] < eps)
                    {
                        needsProjection = true;
                        break;
                    }
                }

                if (!needsProjection)
                    return; // 已经 PSD, 不修改
                // 截断负/零特征值
                for (int i = 0; i < n; i++)
                    if (eig[i] < eps)
                        eig[i] = eps;
                // 重构: Q = V * diag(eig) * V'
                for (int i = 0; i < n; i++)
                {
                    for (int j = i; j < n; j++)
                    {
                        double s = 0;
                        for (int k = 0; k < n; k++)
                            s += V[i, k] * eig[k] * V[j, k];
                        Q[i, j] = s;
                        Q[j, i] = s;
                    }
                }
            }

            /// <summary>
            /// Jacobi 特征分解 (与 ConditionControlledMetric 中相同的算法)
            /// </summary>
            private static void JacobiEigenPSD(double[, ] A, double[] eig, double[, ] V, int n)
            {
                for (int i = 0; i < n; i++)
                    V[i, i] = 1.0;
                for (int iter = 0; iter < 100 * n; iter++)
                {
                    double mx = 0;
                    int p = 0, q = 1;
                    for (int i = 0; i < n; i++)
                        for (int j = i + 1; j < n; j++)
                        {
                            double a = Math.Abs(A[i, j]);
                            if (a > mx)
                            {
                                mx = a;
                                p = i;
                                q = j;
                            }
                        }

                    if (mx < 1e-12)
                        break;
                    double d = A[p, p] - A[q, q];
                    double theta = Math.Abs(d) < 1e-30 ? Math.PI / 4.0 : 0.5 * Math.Atan2(2.0 * A[p, q], d);
                    double c = Math.Cos(theta), s = Math.Sin(theta);
                    double[] rP = new double[n], rQ = new double[n];
                    for (int i = 0; i < n; i++)
                    {
                        rP[i] = c * A[p, i] + s * A[q, i];
                        rQ[i] = -s * A[p, i] + c * A[q, i];
                    }

                    for (int i = 0; i < n; i++)
                    {
                        A[p, i] = rP[i];
                        A[i, p] = rP[i];
                        A[q, i] = rQ[i];
                        A[i, q] = rQ[i];
                    }

                    A[p, p] = c * rP[p] + s * rP[q];
                    A[q, q] = -s * rQ[p] + c * rQ[q];
                    A[p, q] = 0;
                    A[q, p] = 0;
                    for (int i = 0; i < n; i++)
                    {
                        double vp = V[i, p], vq = V[i, q];
                        V[i, p] = c * vp + s * vq;
                        V[i, q] = -s * vp + c * vq;
                    }
                }

                for (int i = 0; i < n; i++)
                    eig[i] = A[i, i];
            }

            public void UpdatePoint(double[] tiy, double tie)
            {
                de_constraint.SetBounds(-tie, -tie);
                for (int j = 0; j < tiy.Length; j++)
                    dy_constraints[j].SetBounds(-tiy[j], -tiy[j]);
            }

            /// <summary>
            /// 更新度量矩阵的 QP 系数，调用 BuildObjective 重建目标函数
            /// </summary>
            public void UpdateMetric(Benders.RiemannianMetric metric)
            {
                BuildObjective(metric);
            }

            /// <summary>
            /// 清除所有割约束（新回调开始时调用）
            /// </summary>
            public void ClearCuts()
            {
                foreach (var c in cuts)
                    cplex.Remove(c);
                cuts.Clear();
                cis.Clear();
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
                    ep = cplex.GetValue(e_var);
                    yp = cplex.GetValues(y_vars);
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
                                tau_beta[j] += cis[c].Y[j] * betas[c];
                        }

                        ci = new Benders.CInf(ec_beta, tau_beta, rhs, true);
                    }
                }

                return ci;
            }

            public void AddCut(Benders.CInf ci)
            {
                var new_cut = ci.ToCut(cplex, y_vars, e_var, 0);
                cplex.Add(new_cut);
                cuts.Add(new_cut);
                cis.Add(ci.Clone());
            }

            public void Dispose()
            {
                if (cplex != null)
                    cplex.Clear();
            }
        }
    }
}
