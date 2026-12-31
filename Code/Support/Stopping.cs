using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.Json;

namespace DBD
{
    static class StopPolicy
    {
        public static readonly string Mode = ReadMode();
        public static bool Consistent => Mode == "consistent";

        static readonly Dictionary<string, long> counts = new Dictionary<string, long>();
        static string ReadMode()
        {
            string mode = Environment.GetEnvironmentVariable("DBD_STOP_POLICY") ?? "current";
            if (mode != "current" && mode != "consistent" && mode != "disabled")
                throw new ArgumentException("Unknown stop policy: " + mode);
            return mode;
        }

        public static bool GapStops(double gap) => Mode != "disabled" && gap < 0.1;
        public static double Distance(double[] weights, double[] a, double ae, double[] b, double be)
        {
            if (weights.Length != a.Length + 1 || b.Length != a.Length)
                throw new ArgumentException("Point/metric dimensions do not match.");
            double value = weights[0] * (be - ae) * (be - ae);
            for (int j = 0; j < a.Length; j++)
                value += weights[j + 1] * (b[j] - a[j]) * (b[j] - a[j]);
            return Math.Sqrt(value);
        }

        static void Count(string key)
        {
            counts.TryGetValue(key, out long n);
            counts[key] = n + 1;
        }

        public static void Observe(int block, int step, double ub, double lb, double gap, bool terminate, bool lowerStalled, double distance, int budget)
        {
            string reason = terminate ? (lowerStalled ? "lower_stalled" : "nonviolated_or_point_unchanged") : distance < 1e-8 ? "zero_distance" : budget >= 0 && step >= budget ? "budget" : GapStops(gap) ? "gap" : "continue";
            Count(reason);
            if (gap < 0.1)
                Count("gap_below_threshold");
            if (ub + 1e-7 * (1 + Math.Abs(lb)) < lb)
                Count("upper_below_lower");
            MechanismAudit.Emit("stop_decision", new { policy = Mode, block, step, upper = MechanismAudit.Finite(ub), lower = MechanismAudit.Finite(lb), gap = MechanismAudit.Finite(gap), reason, budget });
        }

        public static void Finish(string output) => File.WriteAllText(Path.Combine(output, "stopping.json"), JsonSerializer.Serialize(new { policy = Mode, counts }, new JsonSerializerOptions { WriteIndented = true }));
        public static int SelfTest()
        {
            double identity = Distance(new[] { 1.0, 1.0, 1.0 }, new[] { 0.0, 0.0 }, 0, new[] { 3.0, 4.0 }, 12);
            double weighted = Distance(new[] { 0.001, 0.25, 1.0 }, new[] { 0.0, 0.0 }, 0, new[] { 3.0, 4.0 }, 12);
            if (Math.Abs(identity - 13) > 1e-12 || Math.Abs(weighted - Math.Sqrt(18.394)) > 1e-12)
                throw new Exception("Distance self-test failed.");
            if (GapStops(0.09) != (Mode != "disabled") || GapStops(0.1))
                throw new Exception("Stopping self-test failed.");
            Console.WriteLine("PASS " + Mode + " identity/weighted distances and gap stopping");
            return 0;
        }
    }
}
