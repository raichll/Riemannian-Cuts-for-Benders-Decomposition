using System;

namespace DBD
{
    static class BoundsTests
    {
        static void Near(double a, double b, string name)
        {
            if (Math.Abs(a - b) > 2e-5 * (1 + Math.Abs(b)))
                throw new Exception(name + ": " + a + " != " + b);
        }

        public static int Run()
        {
            var inst = new Generic.Instance
            {
                BV = new[]
                {
                    0
                }
            };
            var cut = new Generic.Benders.CInf(1, new[] { 1.0 }, 1, true);
            foreach (bool diagonal in new[]
            {
                true,
                false
            }

            )
            {
                var metric = new Generic.Benders.RiemannianMetric(2, 1);
                metric.NormalizeHistoryNormals = false;
                using var qp = new Generic.MPProRiemann(inst, cut, new[] { 0.0 }, 0, metric, true, false, 0, diagonalOnly: diagonal);
                qp.Solve(out double obj, out _, out double e, out var y, out _, false);
                Near(obj, .5, "identity optimum");
                Near(qp.PointDistance(new[] { 0.0 }, 0, y, e), Math.Sqrt(obj), "identity distance");
                metric.Update(new Generic.Benders.CInf(1, new[] { 2.0 }, 0, true));
                qp.UpdateMetric(metric);
                qp.Solve(out obj, out _, out e, out y, out _, false);
                Near(obj, diagonal ? 2.0 / 7 : 2.0 / 11, "weighted optimum");
                Near(qp.PointDistance(new[] { 0.0 }, 0, y, e), Math.Sqrt(obj), "QP matrix consistency");
                Near(e, diagonal ? 2.0 / 7 : 4.0 / 11, "projected e");
                Near(qp.FeasiblePointDistance(new[] { 0.0 }, 2, new[] { 0.0 }, 1), 0, "epigraph lift");
                if (!double.IsPositiveInfinity(qp.FeasiblePointDistance(new[] { 0.0 }, 0, new[] { 1.1 }, 2)))
                    throw new Exception("box check");
            }

            if (!double.IsPositiveInfinity(ProjectionDistanceBounds.RelativeGap(1, 2)))
                throw new Exception("inverted gap");
            if (!double.IsPositiveInfinity(ProjectionDistanceBounds.RelativeGap(double.MaxValue, 2)))
                throw new Exception("missing upper");
            Near(ProjectionDistanceBounds.RelativeGap(5.1, 5), .1 / 6, "valid gap");
            Near(ProjectionDistanceBounds.RelativeGap(5 - 1e-9, 5), 0, "roundoff gap");
            Console.WriteLine("PASS identity, diagonal/full QP analytic projections, metric refresh, epigraph lift, box rejection, inverted/missing bounds");
            return 0;
        }
    }
}
