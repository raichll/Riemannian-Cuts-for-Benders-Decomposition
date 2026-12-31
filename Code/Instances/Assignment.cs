using System;
using System.Linq;
using System.IO;
using System.Collections.Generic;
using System.Text.Json;
using ILOG.Concert;
using ILOG.CPLEX;
using Exception = System.Exception;

namespace DBD
{
    // One mathematical recourse block and one eta. Exact separability is used only
    // inside the oracle; every call includes all customers and returns one total cut.
    static class SingleUflp
    {
        public const string Tag = "UFLP_SINGLE";
        static readonly Dictionary<Generic.Instance, int[][]> Orders = new();
        public static Generic.Instance Build(FL.Instance fl)
        {
            var a = Generic.Instance.ConvertFromUFL_(fl);
            a.SName = Tag;
            Orders[a] = fl.I.Select(i => fl.J.OrderBy(j => fl.C[j][i]).ThenBy(j => j).ToArray()).ToArray();
            return a;
        }

        public static Generic.Benders.CInf Separate(Generic.Instance a, double[] y, double demand, out double value)
        {
            var fl = (FL.Instance)a.CInstance;
            int n = fl.J.Length, m = fl.I.Length;
            if (demand <= 0 || y.Length != n || y.Any(v => !double.IsFinite(v) || v < -1e-7))
                throw new ArgumentException("Invalid aggregate oracle point");
            if (y.Sum() < demand - 1e-8)
            {
                value = double.PositiveInfinity;
                return new Generic.Benders.CInf(0, Enumerable.Repeat(1.0, n).ToArray(), 1.0, false);
            }

            var beta = new double[n];
            double rhs = 0, primal = 0;
            foreach (int i in fl.I)
            {
                double left = demand, alpha = 0;
                foreach (int j in Orders[a][i])
                {
                    double cost = a.Blocks[0].c[j * m + i], take = Math.Min(Math.Max(0, y[j]), left);
                    primal += take * cost;
                    left -= take;
                    alpha = cost;
                    if (left <= 1e-12)
                        break;
                }

                if (left > 1e-8)
                    throw new InvalidOperationException("Aggregate recourse infeasible");
                // The certificate is for the original demand-one model.
                rhs += alpha;
                foreach (int j in fl.J)
                    beta[j] += Math.Max(0, alpha - a.Blocks[0].c[j * m + i]);
            }

            // Only the temporary oracle value uses the RHS multiplier.
            value = demand * rhs - beta.Select((v, j) => v * y[j]).Sum();
            if (Math.Abs(value - primal) > 1e-7 * (1 + Math.Abs(primal)))
                throw new InvalidOperationException("Aggregate primal-dual mismatch");
            return new Generic.Benders.CInf(1, beta, rhs, false);
        }

        // Independent terminal check: for binary openings, each customer uses its
        // cheapest open facility. Uses original data, not oracle coefficients/cache.
        public static double ValidateInteger(Generic.Instance a, double[] y)
        {
            if (y.Any(v => Math.Abs(v - Math.Round(v)) > 1e-5 || v < -1e-7 || v > 1 + 1e-7))
                throw new InvalidOperationException("Noninteger final solution");
            var fl = (FL.Instance)a.CInstance;
            var open = fl.J.Where(j => y[j] > .5).ToArray();
#if NDR_Baselines
            if (open.Length < 2)
#else
            if (open.Length < 1)
#endif
                throw new InvalidOperationException("Opening constraint violated");
            return fl.I.Sum(i => open.Min(j => fl.C[j][i])) / a.CScale;
        }
    }
}
