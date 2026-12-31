using System;

namespace DBD
{
    internal static class ProjectionDistanceBounds
    {
        public static double Distance(double[] diagonal, double[] originY, double originE, double[] trialY, double trialE)
        {
            if (trialY.Length != originY.Length || diagonal.Length != originY.Length + 1)
                throw new ArgumentException("Projection distance dimensions do not match.");
            double squared = diagonal[0] * (trialE - originE) * (trialE - originE);
            for (int j = 0; j < originY.Length; j++)
            {
                double delta = trialY[j] - originY[j];
                squared += diagonal[j + 1] * delta * delta;
            }

            if (!double.IsFinite(squared) || squared < 0)
                throw new InvalidOperationException("Invalid diagonal projection distance.");
            return Math.Sqrt(squared);
        }

        // The caller supplies the exact quadratic matrix used by the projection QP.
        public static double Distance(double[, ] matrix, double[] originY, double originE, double[] trialY, double trialE)
        {
            int n = originY.Length + 1;
            if (trialY.Length + 1 != n || matrix.GetLength(0) != n || matrix.GetLength(1) != n)
                throw new ArgumentException("Projection distance dimensions do not match.");
            var delta = new double[n];
            delta[0] = trialE - originE;
            for (int i = 1; i < n; i++)
                delta[i] = trialY[i - 1] - originY[i - 1];
            double squared = 0, magnitude = 0;
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                {
                    double term = delta[i] * matrix[i, j] * delta[j];
                    squared += term;
                    magnitude += Math.Abs(term);
                }

            if (!double.IsFinite(squared) || squared < -1e-12 * (1 + magnitude))
                throw new InvalidOperationException("Invalid projection quadratic distance.");
            return Math.Sqrt(Math.Max(0, squared));
        }

        public static double RelativeGap(double upper, double lower)
        {
            if (!double.IsFinite(upper) || upper == double.MaxValue || !double.IsFinite(lower) || upper < 0 || lower < 0)
                return double.PositiveInfinity;
            double tolerance = 1e-7 * (1 + Math.Max(Math.Abs(upper), Math.Abs(lower)));
            if (upper < lower - tolerance)
                return double.PositiveInfinity; // An inverted interval is not convergence.
            return Math.Max(0, upper - lower) / (1 + Math.Abs(lower));
        }
    }
}
