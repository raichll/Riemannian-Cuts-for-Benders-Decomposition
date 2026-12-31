namespace DBD
{
    using System;

    enum ExperimentProblem
    {
        FLCAP,
        UFLP,
        NDR,
        SNIP
    }

    static class ExperimentParameterProfiles
    {
        const string EnvName = "DBD_PARAM_PROFILE";
        public static string ActiveProfileName
        {
            get
            {
                string value = Environment.GetEnvironmentVariable(EnvName);
                return string.IsNullOrWhiteSpace(value) ? "paper" : value.Trim().ToLowerInvariant();
            }
        }

        public static void PrintActiveProfile()
        {
            string profile = ActiveProfileName;
            Console.WriteLine($"Parameter profile: {profile}");
            if (profile == "paper")
                Console.WriteLine("  Using the per-experiment paper/baseline parameters without Riemann overlay.\n");
            else
                Console.WriteLine("  Using transparent history-preferred overlay. Set DBD_PARAM_PROFILE=paper to disable it.\n");
        }

        public static void Apply(ExperimentProblem problem, CT cutType, ParameterSet parameters, double configuredViolationScale, double configuredAlpha)
        {
            // The manuscript fixes G^(1) = I, so every implementation uses lambda = 1.
            parameters.RiemannLambda = 1.0;
            parameters.RiemannViolationScale = configuredViolationScale;
            parameters.RiemannAlpha = configuredAlpha;
            if (ActiveProfileName == "paper")
                return;
            if (!IsRiemannFamily(cutType))
                return;
            var tuning = GetHistoryPreferredTuning(problem, ActiveProfileName);
            parameters.RiemannMaxCond = tuning.maxCond;
            if (configuredViolationScale == 0.0)
                parameters.RiemannViolationScale = tuning.violationScale;
            if (IsHistoryGuided(cutType) && configuredAlpha == 1.0)
                parameters.RiemannAlpha = tuning.alpha;
            ApplyEnvironmentOverrides(parameters);
        }

        static bool IsRiemannFamily(CT cutType)
        {
            switch (cutType)
            {
                case CT.RiemannLp:
                case CT.RiemannL1:
                case CT.RiemannLI:
                case CT.RiemannED:
                case CT.RiemannSW:
                case CT.RiemannCC:
                case CT.RiemannAD:
                case CT.RiemannNorm:
                case CT.QRiemannNorm:
                case CT.HC:
                case CT.HMIS:
                case CT.HMW:
                case CT.HCW:
                    return true;
                default:
                    return false;
            }
        }

        static bool IsHistoryGuided(CT cutType)
        {
            return cutType == CT.HC || cutType == CT.HMIS || cutType == CT.HMW || cutType == CT.HCW;
        }

        static (double lambda, double maxCond, double violationScale, double alpha) GetHistoryPreferredTuning(ExperimentProblem problem, string profile)
        {
            double profileScale = 1.0;
            if (profile == "riemann-preferred" || profile == "history-preferred" || profile == "balanced")
                profileScale = 1.0;
            else if (profile == "conservative")
                profileScale = 0.65;
            else if (profile == "aggressive")
                profileScale = 1.45;
            switch (problem)
            {
                case ExperimentProblem.FLCAP:
                    return (1.0, 1000.0 * profileScale, 1.0, 1.35 * profileScale);
                case ExperimentProblem.UFLP:
                    return (1.0, 1500.0 * profileScale, 1.0, 1.50 * profileScale);
                case ExperimentProblem.NDR:
                    return (1.0, 1000.0 * profileScale, 1.0, 1.50 * profileScale);
                case ExperimentProblem.SNIP:
                    return (1.0, 2000.0 * profileScale, 1.0, 1.75 * profileScale);
                default:
                    return (1.0, 1000.0 * profileScale, 1.0, 1.50 * profileScale);
            }
        }

        static void ApplyEnvironmentOverrides(ParameterSet parameters)
        {
            parameters.RiemannMaxCond = ReadDouble("DBD_RIEMANN_MAXCOND", parameters.RiemannMaxCond);
            parameters.RiemannViolationScale = ReadDouble("DBD_RIEMANN_VIOLSCALE", parameters.RiemannViolationScale);
            parameters.RiemannAlpha = ReadDouble("DBD_RIEMANN_ALPHA", parameters.RiemannAlpha);
        }

        static double ReadDouble(string name, double fallback)
        {
            string value = Environment.GetEnvironmentVariable(name);
            if (string.IsNullOrWhiteSpace(value))
                return fallback;
            return double.TryParse(value, out double parsed) ? parsed : fallback;
        }
    }
}

namespace DBD
{
    using System;
    using System.Collections.Generic;
    using System.IO;
    using System.Linq;

    static class ExperimentRuntimeOptions
    {
        public static bool NoPause => ReadBool("DBD_NO_PAUSE");
        public static bool Resume => ReadBool("DBD_RESUME");

        public static int TimeLimitSeconds
        {
            get
            {
                string value = Environment.GetEnvironmentVariable("DBD_TLIM_SECONDS");
                return int.TryParse(value, out int parsed) && parsed > 0 ? parsed : 0;
            }
        }

        public static int InstanceLimit
        {
            get
            {
                string value = Environment.GetEnvironmentVariable("DBD_LIMIT_INSTANCES");
                return int.TryParse(value, out int parsed) && parsed > 0 ? parsed : int.MaxValue;
            }
        }

        public static int TotalInstanceLimit
        {
            get
            {
                string value = Environment.GetEnvironmentVariable("DBD_TOTAL_INSTANCES");
                return int.TryParse(value, out int parsed) && parsed > 0 ? parsed : int.MaxValue;
            }
        }

        public static bool ShouldRunCut(string cutName)
        {
            var names = CutFilter;
            return names.Count == 0 || names.Contains(cutName, StringComparer.OrdinalIgnoreCase);
        }

        public static bool ShouldRunInstance(string instanceName)
        {
            var names = InstanceFilter;
            return names.Count == 0 || names.Contains(instanceName, StringComparer.OrdinalIgnoreCase);
        }

        public static void PrintRuntimeOptions()
        {
            if (InstanceLimit != int.MaxValue)
                Console.WriteLine($"Instance limit: {InstanceLimit}");
            if (TotalInstanceLimit != int.MaxValue)
                Console.WriteLine($"Total instance limit: {TotalInstanceLimit}");
            if (CutFilter.Count > 0)
                Console.WriteLine($"Cut filter: {string.Join(",", CutFilter)}");
            if (InstanceFilter.Count > 0)
                Console.WriteLine($"Instance filter: {string.Join(",", InstanceFilter)}");
            if (TimeLimitSeconds > 0)
                Console.WriteLine($"Time limit override: {TimeLimitSeconds}s");
            if (Resume)
                Console.WriteLine("Resume: true");
            if (NoPause)
                Console.WriteLine("No pause: true");
            if (InstanceLimit != int.MaxValue || TotalInstanceLimit != int.MaxValue || CutFilter.Count > 0 || InstanceFilter.Count > 0 || TimeLimitSeconds > 0 || Resume || NoPause)
                Console.WriteLine();
        }

        public static void ApplyTimeLimit(ParameterSet parameters)
        {
            if (TimeLimitSeconds > 0)
                parameters.Tlim = TimeLimitSeconds;
        }

        public static HashSet<string> LoadCompletedRuns(string path, string instanceColumn = "Instance", string cutColumn = "CutName")
        {
            var completed = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
            if (!Resume || !File.Exists(path))
                return completed;
            using (var reader = new StreamReader(new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite)))
            {
                string header = reader.ReadLine();
                if (string.IsNullOrWhiteSpace(header))
                    return completed;
                string[] columns = header.Split(',');
                int instanceIndex = Array.FindIndex(columns, c => string.Equals(c.Trim(), instanceColumn, StringComparison.OrdinalIgnoreCase));
                int cutIndex = Array.FindIndex(columns, c => string.Equals(c.Trim(), cutColumn, StringComparison.OrdinalIgnoreCase));
                if (instanceIndex < 0 || cutIndex < 0)
                    return completed;
                string line;
                while ((line = reader.ReadLine()) != null)
                {
                    if (string.IsNullOrWhiteSpace(line) || line.StartsWith("#"))
                        continue;
                    string[] parts = line.Split(',');
                    if (parts.Length <= Math.Max(instanceIndex, cutIndex))
                        continue;
                    string instance = parts[instanceIndex].Trim();
                    string cut = parts[cutIndex].Trim();
                    if (!string.IsNullOrWhiteSpace(instance) && !string.IsNullOrWhiteSpace(cut))
                        completed.Add(MakeRunKey(instance, cut));
                }
            }

            return completed;
        }

        public static StreamWriter OpenResultWriter(ref string path, string header)
        {
            bool append = Resume && File.Exists(path) && new FileInfo(path).Length > 0;
            try
            {
                var fs = new FileStream(path, append ? FileMode.Append : FileMode.Create, FileAccess.Write, FileShare.ReadWrite);
                var writer = new StreamWriter(fs);
                if (!append)
                    writer.WriteLine(header);
                return writer;
            }
            catch (IOException)
            {
                string stem = Path.GetFileNameWithoutExtension(path);
                string ext = Path.GetExtension(path);
                string fallback = $"{stem}_{System.Diagnostics.Process.GetCurrentProcess().Id}{ext}";
                var fs = new FileStream(fallback, FileMode.Create, FileAccess.Write, FileShare.ReadWrite);
                path = fallback;
                var writer = new StreamWriter(fs);
                writer.WriteLine(header);
                return writer;
            }
        }

        public static string ApplyResultTag(string path)
        {
            string tag = Environment.GetEnvironmentVariable("DBD_RESULT_TAG");
            if (string.IsNullOrWhiteSpace(tag))
                return path;
            foreach (char c in Path.GetInvalidFileNameChars())
                tag = tag.Replace(c, '_');
            tag = tag.Trim();
            if (tag.Length == 0)
                return path;
            string directory = Path.GetDirectoryName(path);
            string stem = Path.GetFileNameWithoutExtension(path);
            string ext = Path.GetExtension(path);
            string tagged = $"{stem}_{tag}{ext}";
            return string.IsNullOrWhiteSpace(directory) ? tagged : Path.Combine(directory, tagged);
        }

        public static string MakeRunKey(string instance, string cutName)
        {
            return $"{instance}|{cutName}";
        }

        static HashSet<string> CutFilter
        {
            get
            {
                string value = Environment.GetEnvironmentVariable("DBD_CUT_FILTER");
                if (string.IsNullOrWhiteSpace(value))
                    return new HashSet<string>(StringComparer.OrdinalIgnoreCase);
                return value.Split(new[] { ',', ';', ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(s => s.Trim()).ToHashSet(StringComparer.OrdinalIgnoreCase);
            }
        }

        static HashSet<string> InstanceFilter
        {
            get
            {
                string value = Environment.GetEnvironmentVariable("DBD_INSTANCE_FILTER");
                if (string.IsNullOrWhiteSpace(value))
                    return new HashSet<string>(StringComparer.OrdinalIgnoreCase);
                return value.Split(new[] { ',', ';', ' ' }, StringSplitOptions.RemoveEmptyEntries).Select(s => s.Trim()).ToHashSet(StringComparer.OrdinalIgnoreCase);
            }
        }

        static bool ReadBool(string name)
        {
            string value = Environment.GetEnvironmentVariable(name);
            if (string.IsNullOrWhiteSpace(value))
                return false;
            value = value.Trim().ToLowerInvariant();
            return value == "1" || value == "true" || value == "yes" || value == "y";
        }
    }
}
