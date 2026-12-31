using System;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Serialization;
using System.Text.Json.Nodes;
using ILOG.CPLEX;

namespace DBD
{
    static class NetexpBaselineRun
    {
        static readonly JsonSerializerOptions Options = new()
        {
            WriteIndented = true,
            Converters =
            {
                new JsonStringEnumConverter()
            }
        };
        public static int Main(string[] args)
        {
            if (args.Length != 5)
                return 2;
            string output = Path.GetFullPath(args[4]);
            try
            {
                string method = args[1];
                double limit = double.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture);
                if (!new[]
                {
                    "C",
                    "MIS",
                    "CW",
                    "MW"
#if MIPLIB_MIS
                }.Contains(method) || (limit != 10 && limit != 60 && limit != 3600))
#else
                }.Contains(method) || (limit != 10 && limit != 3600))
#endif
                    throw new Exception("Unreviewed method or budget");
                using var doc = JsonDocument.Parse(File.ReadAllText(Path.Combine(args[3], method + ".json")));
                var raw = doc.RootElement.GetProperty("parameters");
                foreach (var x in raw.EnumerateObject())
                    if (typeof(ParameterSet).GetProperty(x.Name) == null)
                        throw new Exception("Unknown parameter " + x.Name);
                var p = JsonSerializer.Deserialize<ParameterSet>(raw.GetRawText(), Options);
                if (p.CT.ToString() != method || p.Tlim != 3600 || p.Conv != .001 || p.HMax != 10 || p.CPBMax != 10 || p.ReSol || !p.ExactLazyCheck || p.TSKP || p.TSPOC || p.WFS != 0 || p.RooNI != 0 || p.RooG != 0 || p.GCW != .1 || p.DiagRiemann || p.DirectDiagonalRiemann)
                    throw new Exception("Frozen controls mismatch");
                var data = JsonSerializer.Deserialize<PublishedRun.Prepared>(File.ReadAllText(args[0]));
#if NetExp_Baselines
                if (data.epsilon <= 0 || data.CY.Length != data.f.Length || data.c.Any(x => x != 0))
                    throw new Exception("Invalid NetExp reference/domain");
#else
                if (data.epsilon <= 0 || data.CY.Length != data.f.Length)
                    throw new Exception("Invalid MIPLIB reference/domain");
#endif
                p.CY = (double[])data.CY.Clone();
                p.Tlim = limit;
                var a = PublishedRun.Instance(data);
                a.MasterRandomSeed = 20260930;
                using (var c = new Cplex())
                {
                    c.SetOut(null);
                    c.SetParam(Cplex.Param.Threads, 1);
                    c.SetParam(Cplex.Param.RandomSeed, 20260930);
                    MechanismAudit.ActualRandomSeed = c.GetParam(Cplex.Param.RandomSeed);
                }

                if (File.Exists(Path.Combine(output, "effective_parameters.json")))
                    throw new Exception("Never overwrite a trial");
                File.WriteAllText(Path.Combine(output, "effective_parameters.json"), JsonSerializer.Serialize(p, Options));
#if NetExp_Baselines
                File.WriteAllText(Path.Combine(output, "effective_config.json"), JsonSerializer.Serialize(new { family = "NetExp", method, data.name, route = p.SR.ToString(), scale = p.Scale.ToString(), normalizationP = p.p, p.Tlim, p.Conv, threads = 1, seed = 20260930, fractionalDepth = 0, blocks = 1, solverIntegralityTolerance = 1e-9, exactOraclePoints = true, cachePointEquality = "exact", reference = "historical_NetExp_certified_binary_reference", variables = data.f.Length }, Options));
#else
                File.WriteAllText(Path.Combine(output, "effective_config.json"), JsonSerializer.Serialize(new { family = "MIPLIB", method, data.name, route = p.SR.ToString(), scale = p.Scale.ToString(), normalizationP = p.p, p.Tlim, p.Conv, threads = 1, seed = 20260930, fractionalDepth = 0, blocks = 1, solverIntegralityTolerance = 1e-9, exactOraclePoints = true, cachePointEquality = "exact", reference = "historical_MIPLIB_certified_binary_reference", variables = data.f.Length }, Options));
#endif
                MechanismAudit.Start(a.Name, method, p);
                var sol = BBC.Solve(a, p, 0);
                MechanismAudit.Finish(sol);
                StopPolicy.Finish(output);
                File.WriteAllText(Path.Combine(output, "solution.json"), JsonSerializer.Serialize(new { sol.Time, sol.ValidationStatus, sol.HitTimeLimit, sol.MasterObjectiveValue, sol.ValidationGap, sol.Y, sol.E, Objective = MechanismAudit.Finite(sol.ObjectiveValue), Gap = MechanismAudit.Finite(sol.Gap), Bound = MechanismAudit.Finite(sol.BestBound) }, Options));
                if (sol.ValidationStatus != "Validated" && sol.ValidationStatus != "NoIncumbent")
                    throw new Exception("Terminal validation failed");
                return 0;
            }
            catch (Exception e)
            {
                File.WriteAllText(Path.Combine(output, "failure.json"), JsonSerializer.Serialize(new { error = e.ToString() }, Options));
                Console.Error.WriteLine(e);
                return 1;
            }
        }
    }
}
