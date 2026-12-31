#if FLACP_Baselines || FLACP_C || NDR_Baselines
namespace DBD
{
    using System;
    using System.Collections.Generic;
    using System.Linq;
    using System.IO;

    class Program_FLCAP
    {
        public static ParameterSet ConfigureCutParameters(CT cutType, Generic.Instance instance)
        {
            var parms = new ParameterSet()
            {
                CT = cutType,
                SR = SR.Generic,
                Tlim = 500,
                Conv = 0.001,
                HMax = 10,
                FCB = true,
                AddNu = true,
                ReOpt = true,
                W0 = 1,
                SIIO = false,
                ST = ST.Multi,
                NT = 1,
                GCW = 0,
                WFS = 1.0,
                GSw = 0.001,
                CPBMax = 10,
                ComFeas = false,
                PurgeLazy = false,
                SSP = 1,
                RooNI = 5,
                RooG = 5e-4,
                SSize = instance.K,
                TSKP = false
            };
            switch (cutType)
            {
                case CT.L1:
                    parms.SR = SR.GPL;
                    parms.p = 1;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.LI:
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.Lp:
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.L1R:
                    parms.SR = SR.PrLS;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.CW:
                    parms.SR = SR.PrLS;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = true;
                    parms.ReSol = false;
                    parms.ExactLazyCheck = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.MW:
                    parms.SR = SR.PrLS;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = false;
                    parms.ReSol = false;
                    parms.ExactLazyCheck = true;
                    parms.Scale = Scale.None;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.MIS:
                    parms.SR = SR.PrS;
                    parms.p = -1;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                case CT.C:
                    parms.SR = SR.Generic;
                    parms.p = 0;
                    parms.FNorm = false;
                    parms.CompInf = false;
                    parms.TauBased = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = false;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                case CT.RiemannLp:
                    parms.DiagRiemann = false;
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannL1:
                    parms.DiagRiemann = true;
                    parms.SR = SR.GPL;
                    parms.p = 1;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannLI:
                    parms.DiagRiemann = true;
                    parms.SR = SR.GPL;
                    parms.p = int.MaxValue;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannED:
                    parms.DiagRiemann = false;
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannSW:
                    parms.DiagRiemann = true;
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannCC:
                    parms.DiagRiemann = true;
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannAD:
                    parms.DiagRiemann = true;
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannNorm:
                case CT.QRiemannNorm:
                    parms.DiagRiemann = false;
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                // ─────── H-历史诱导线性割 (沿用 base 割的 SR/Scale/...) ───────
                // 注意 HC 路由经 MIS 框架 (BaseLinear: HC → MIS), 故配置沿用 MIS 而非 C
                // α=0 或 t=0 时, α·(φ_i-1) = 0, MIS 归一化退化为 π₀=1 ≡ C 割
                case CT.HC:
                    parms.SR = SR.Generic;
                    parms.p = -1;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                case CT.HMIS:
                    parms.SR = SR.Generic;
                    parms.p = -1;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                case CT.HMW:
                    parms.SR = SR.Generic;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.HCW:
                    parms.SR = SR.Generic;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = true;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
            }

            if (instance.CY != null)
                parms.CY = instance.CY.ToArray();
            ExperimentRuntimeOptions.ApplyTimeLimit(parms);
            return parms;
        }
    }
}
#endif

#if FLACP_Baselines || FLACP_C || NDR_Baselines
namespace DBD
{
    using System;
    using System.Collections.Generic;
    using System.Linq;
    using System.IO;

    class Program_NDR
    {
        public static ParameterSet ConfigureParams(CT cutType, SR sr, Generic.Instance instance)
        {
            // ===== 基线 (论文 §5.1.3 NDR 类问题) =====
            var parms = new ParameterSet()
            {
                CT = cutType,
                SR = sr,
                Tlim = 500,
                Conv = 0.001,
                HMax = 5, // 论文用 HMax=5
                FCB = true,
                AddNu = true,
                ReOpt = true,
                W0 = 1,
                SIIO = false,
                ST = ST.Multi,
                NT = 1,
                GCW = 0,
                WFS = 0.1,
                GSw = 0.001,
                CPBMax = 10, // 论文用 CPBMax=10, WFS=0.1
                ComFeas = false,
                PurgeLazy = false,
                SSP = 1,
                RooNI = 5,
                RooG = 5e-4,
                SSize = instance.K,
                TSKP = false
            };
            switch (cutType)
            {
                case CT.CW:
                    parms.SR = SR.PrLS;
                    parms.TauBased = true;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.MW:
                    parms.SR = SR.PrLS;
                    parms.ReSol = false;
                    parms.Scale = Scale.Mean;
                    parms.ExactLazyCheck = true;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.MIS:
                    parms.SR = SR.PrS;
                    parms.ExactLazyCheck = true;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                case CT.C:
                    parms.SR = SR.GPL;
                    parms.p = 0;
                    parms.FNorm = false;
                    parms.CompInf = false;
                    parms.TauBased = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = false;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                case CT.Lp:
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                case CT.RiemannLp:
                    parms.SR = SR.GPL;
                    parms.DiagRiemann = false;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    // ── NDR 黎曼优势调参 ──
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 500; // 中等 MaxCond
                    break;
                case CT.RiemannED:
                case CT.RiemannSW:
                case CT.RiemannCC:
                case CT.RiemannAD:
                case CT.RiemannNorm:
                case CT.QRiemannNorm:
                    parms.SR = SR.GPL;
                    parms.DiagRiemann = true;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    // ── NDR 黎曼优势调参 ──
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 500;
                    break;
                // ─────── H-历史诱导线性割 (HC 路由经 MIS, 沿用 MIS 配置) ───────
                case CT.HC:
                    parms.SR = SR.Generic;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 500;
                    break;
                case CT.HMIS:
                    parms.SR = SR.Generic;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 500;
                    break;
                case CT.HMW:
                    parms.SR = SR.Generic;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 500;
                    break;
                case CT.HCW:
                    parms.SR = SR.PrLS;
                    parms.TauBased = true;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = true;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 500;
                    break;
            }

            if (instance.CY != null)
                parms.CY = instance.CY.ToArray();
            ExperimentRuntimeOptions.ApplyTimeLimit(parms);
            return parms;
        }
    }
}
#endif

#if NETWORK || PMEDIAN
namespace DBD
{
    using System;
    using System.Collections.Generic;
    using System.Linq;
    using System.IO;

    class Program_UFLP
    {
        public static ParameterSet ConfigureParams(CT cutType, Generic.Instance instance)
        {
            // ===== 通用基线 (严格对齐 Hosseini & Turner 2025 §5.1.3) =====
            var parms = new ParameterSet()
            {
                CT = cutType,
                SR = SR.GPL, // 默认 GPL (各 case 中按需覆盖)
                // ---- 时限 / 收敛 (原文 UFLP §5.3) ----
                Tlim = 500, // 原文: time limit of 3,600 seconds
                Conv = 0.001, // 原文: optimality gap threshold of 0.1%
                Slim = false, // 原文 agc=false
                // ---- root-node 早停 (原文 §5.1.3) ----
                // "aborting the cut loop when less than a 0.05% reduction in
                //  optimality gap was observed within the last five iterations"
                RooNI = 5, // 原文: 5 iterations
                RooG = 5e-4, // 原文: 0.05% = 5e-4
                // ---- in-out 稳定化 (原文 §5.1.3) ----
                // "convex combination of (y^,eta^) and core point with
                //  0.1 weight assigned to core point"
                WFS = 0.1, // 原文: 0.1
                // ---- fractional separation 限制 (原文 §5.1.3) ----
                // "restricted the separation of fractional solutions to nodes
                //  with depth at most five"
                HMax = 5, // 原文: depth at most 5
                // ---- GPA/DDMA 内层迭代上限 (原文 §5.1.3) ----
                // "We ran GPA for a maximum of 10 iterations ...
                //  We ran DDMA for a maximum of 10 iterations"
                CPBMax = 10, // 原文: 10 iterations
                // ---- 其他稳定化 ----
                FCB = true,
                AddNu = true,
                ReOpt = true,
                W0 = 1,
                SIIO = false,
                ST = ST.Multi,
                NT = 1,
                GCW = 0,
                GSw = 0.001,
                ComFeas = false, // 原文 com_feas=false
                SSize = 1, // UFLP 单场景
                PurgeLazy = false,
                SSP = 1,
                TSKP = true, // 原文 sskp=true (knapsack-based cut lifting)
                Scale = Scale.Mean, // 原文 §F.1 coefficient scaling
                // ---- 默认关闭 (各 case 中按需打开) ----
                FNorm = true,
                CompInf = false,
                TauBased = false,
                ReSol = false,
                InPOC = false,
                TSPOC = false, // 原作者 Main.cs UFLP 取 ppc=false
                TSVI1 = false,
                TSVI2 = false,
                PassFeas = false,
                DiagRiemann = false,
                p = 2,
            };
            // ===== 按割类型分支 =====
            switch (cutType)
            {
                // ---- ℓp 深度割 (原文 §2.2 / §5.1.2) ----
                case CT.Lp:
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true; // in-out 启用
                    parms.TSPOC = false; // 原作者 ppc=false for UFLP
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                // ---- CW (原文 §3.3.4 Conforti-Wolsey) ----
                case CT.CW:
                    parms.SR = SR.PrLS;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                // ---- MW (原文 §3.3.3 Magnanti-Wong-Papadakos) ----
                case CT.MW:
                    parms.SR = SR.Generic;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    break;
                // ---- MIS (原文 §3.3 MISD: w0=1, wi=0/1) ----
                case CT.MIS:
                    parms.SR = SR.PrS;
                    parms.ExactLazyCheck = true;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None; // MIS 不做 coefficient scaling
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                // ---- C (Classic Benders, 原文 §3.3.1) ----
                case CT.C:
                    parms.SR = SR.Generic;
                    parms.p = 2;
                    parms.FNorm = false;
                    parms.CompInf = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = false;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    break;
                // ---- 黎曼割 (全矩阵): 完全继承 Lp 参数 ----
                case CT.RiemannLp:
                    parms.DiagRiemann = false; // 全矩阵度量
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false; // ★ 与 Lp 一致
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 1000; // 高 MaxCond 允许更强各向异性
                    break;
                // ---- 黎曼割 (对角): R_Nm / R_Nm^(1) / R_Nm^(3) 主要变体 ----
                case CT.RiemannNorm:
                case CT.QRiemannNorm:
                    parms.DiagRiemann = true; // 对角度量 (推荐变体)
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false; // ★ 与 Lp 一致
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 1000;
                    break;
                // ---- 黎曼割其他记忆/谱控制变体 (备用) ----
                case CT.RiemannED:
                case CT.RiemannSW:
                case CT.RiemannCC:
                case CT.RiemannAD:
                    parms.DiagRiemann = true;
                    parms.SR = SR.GPL;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false; // ★ 与 Lp 一致
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 1000;
                    break;
                // ─────── H-历史诱导线性割 (HC 路由经 MIS, 沿用 MIS 配置) ───────
                case CT.HC:
                    parms.SR = SR.Generic;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 1000;
                    break;
                case CT.HMIS:
                    parms.SR = SR.Generic;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = false;
                    parms.ReSol = false;
                    parms.Scale = Scale.None;
                    parms.InPOC = false;
                    parms.TSPOC = false;
                    parms.TSVI1 = false;
                    parms.TSVI2 = true;
                    parms.PassFeas = false;
                    parms.W0 = 1.0;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 1000;
                    break;
                case CT.HMW:
                    parms.SR = SR.Generic;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = false;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 1000;
                    break;
                case CT.HCW:
                    parms.SR = SR.PrLS;
                    parms.p = 2;
                    parms.FNorm = true;
                    parms.CompInf = true;
                    parms.TauBased = true;
                    parms.ReSol = true;
                    parms.Scale = Scale.Mean;
                    parms.InPOC = true;
                    parms.TSPOC = false;
                    parms.TSVI1 = true;
                    parms.TSVI2 = true;
                    parms.PassFeas = true;
                    parms.RiemannLambda = 1.0;
                    parms.RiemannMaxCond = 1000;
                    break;
            }

            if (instance.CY != null)
                parms.CY = instance.CY.ToArray();
            ExperimentRuntimeOptions.ApplyTimeLimit(parms);
            return parms;
        }
    }
}
#endif
