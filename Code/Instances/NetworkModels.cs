using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
using System.Text.Json;
using System.Text.Json.Nodes;
using ILOG.Concert;
using ILOG.CPLEX;
using Exception = System.Exception;

namespace DBD
{
    static class PublishedRun
    {
        public class Row
        {
            public int[] indices { get; set; }
            public double[] values { get; set; }
            public string sense { get; set; }
            public double rhs { get; set; }
        }

        public class Original
        {
            public string name { get; set; }
            public string source { get; set; }
            public string sha256 { get; set; }
            public string[] names { get; set; }
            public string[] types { get; set; }
            public double[] cost { get; set; }
            public double? [] lower { get; set; }
            public double? [] upper { get; set; }
            public double objective_constant { get; set; }
            public Row[] rows { get; set; }
        }

        public class Mapping
        {
            public int original { get; set; }
            public int[] bits { get; set; }
            public double[] weights { get; set; }
            public double upper { get; set; }
            public double offset { get; set; }
        }

        public class Prepared
        {
            public string name { get; set; }
            public string original_model { get; set; }
            public Mapping[] mapping { get; set; }
            public int[] continuous { get; set; }
            public double[] f { get; set; }
            public double[] c { get; set; }
            public Row[] master { get; set; }
            public Row[] recourse { get; set; }
            public double[] CY { get; set; }
            public double[] coreX { get; set; }
            public double cutoff_upper { get; set; }
            public double objective_constant { get; set; }
            public double epsilon { get; set; }
        }

        public class Settings
        {
            public string id { get; set; }
            public string method { get; set; }
            public int HMax { get; set; } = 5;
            public int CPBMax { get; set; } = 1;
            public double maxCond { get; set; } = 500;
        }

        static T Read<T>(string p) => JsonSerializer.Deserialize<T>(File.ReadAllText(p));
        static void Save(string p, object v) => File.WriteAllText(p, JsonSerializer.Serialize(v, new JsonSerializerOptions { WriteIndented = true }));
        static void Setup(Cplex c, double limit)
        {
            c.SetOut(null);
            c.SetParam(Cplex.Param.Threads, 1);
            c.SetParam(Cplex.Param.RandomSeed, 202009243);
            c.SetParam(Cplex.Param.TimeLimit, limit);
            c.SetParam(Cplex.Param.MIP.Tolerances.Integrality, 1e-9);
        }

        static void AddRows(Cplex c, INumVar[] vars, IEnumerable<Row> rows)
        {
            foreach (var r in rows)
            {
                var e = c.LinearNumExpr();
                for (int j = 0; j < r.indices.Length; j++)
                    e.AddTerm(r.values[j], vars[r.indices[j]]);
                if (r.sense == ">")
                    c.AddGe(e, r.rhs);
                else if (r.sense == "<")
                    c.AddLe(e, r.rhs);
                else
                    c.AddEq(e, r.rhs);
            }
        }

        static void Witness(string input, string output)
        {
            var o = Read<Original>(input);
            using var c = new Cplex();
            Setup(c, 60);
            var v = new INumVar[o.cost.Length];
            for (int j = 0; j < v.Length; j++)
            {
                if (!new[]
                {
                    "C",
                    "I",
                    "B"
                }.Contains(o.types[j]))
                    throw new Exception("Unsupported original variable type");
                v[j] = c.NumVar(o.lower == null ? 0 : o.lower[j] ?? -double.MaxValue, o.upper[j] ?? double.MaxValue, o.types[j] == "C" ? NumVarType.Float : o.types[j] == "B" ? NumVarType.Bool : NumVarType.Int, o.names[j]);
            }

            AddRows(c, v, o.rows);
            var objective = c.LinearNumExpr();
            objective.AddTerms(o.cost, v);
            objective.Constant = o.objective_constant;
            c.AddMinimize(objective);
            c.SetParam(Cplex.Param.MIP.Tolerances.MIPGap, .1);
            bool ok = c.Solve();
            if (!ok)
                throw new Exception("No original-model feasible witness within preparation budget");
            Save(Path.Combine(output, "raw_witness.json"), new { values = c.GetValues(v), objective = c.ObjValue, bound = c.GetBestObjValue(), status = c.GetStatus().ToString(), preparation_only = true });
        }

        static IEnumerable<Row> GE(Row r)
        {
            if (r.sense == ">" || r.sense == "=")
                yield return new Row
                {
                    indices = r.indices,
                    values = r.values,
                    sense = ">",
                    rhs = r.rhs
                };
            if (r.sense == "<" || r.sense == "=")
                yield return new Row
                {
                    indices = r.indices,
                    values = r.values.Select(x => -x).ToArray(),
                    sense = ">",
                    rhs = -r.rhs
                };
        }

        static void Prepare(string input, string verified, string output)
        {
            var o = Read<Original>(input);
            var vv = JsonNode.Parse(File.ReadAllText(verified));
            double ub = vv["objective"].GetValue<double>();
            if (!vv["passed"].GetValue<bool>())
                throw new Exception("Independent original witness not passed");
            var maps = new List<Mapping>();
            var fs = new List<double>();
            var ci = Enumerable.Range(0, o.cost.Length).Where(j => o.types[j] == "C").ToArray();
            var cmap = ci.Select((j, k) => (j, k)).ToDictionary(x => x.j, x => x.k);
            foreach (int j in Enumerable.Range(0, o.cost.Length).Where(j => o.types[j] != "C"))
            {
                double lowerObjective = Enumerable.Range(0, o.cost.Length).Where(k => o.cost[k] < 0).Sum(k => o.cost[k] * (o.upper[k] ?? throw new Exception("Unbounded negative-cost coefficient")));
                double upper = o.upper[j] ?? double.PositiveInfinity;
                if (o.cost[j] > 0)
                    upper = Math.Min(upper, Math.Floor((ub - o.objective_constant - lowerObjective + 1e-6 * (1 + Math.Abs(ub))) / o.cost[j]));
                if (!double.IsFinite(upper) || upper < 0 || upper > 1e12)
                    throw new Exception("Cannot derive finite optimum-preserving nonnegative integer bound: " + o.names[j]);
                var bits = new List<int>();
                var weights = new List<double>();
                for (double w = 1; w <= upper; w *= 2)
                {
                    bits.Add(fs.Count);
                    weights.Add(w);
                    fs.Add(o.cost[j] * w);
                }

                maps.Add(new Mapping { original = j, bits = bits.ToArray(), weights = weights.ToArray(), upper = Math.Floor(upper) });
            }

            int n = fs.Count;
            var map = maps.ToDictionary(x => x.original);
            var master = new List<Row>();
            var recourse = new List<Row>();
            void Convert(Row r)
            {
                var d = new SortedDictionary<int, double>();
                for (int t = 0; t < r.indices.Length; t++)
                {
                    int j = r.indices[t];
                    double val = r.values[t];
                    if (map.TryGetValue(j, out var mp))
                    {
                        for (int k = 0; k < mp.bits.Length; k++)
                            d[mp.bits[k]] = d.GetValueOrDefault(mp.bits[k]) + val * mp.weights[k];
                    }
                    else
                        d[n + cmap[j]] = d.GetValueOrDefault(n + cmap[j]) + val;
                }

                var nz = d.Where(x => Math.Abs(x.Value) > 0).ToArray();
                if (nz.Length == 0)
                {
                    if (r.rhs > 1e-8)
                        throw new Exception("Impossible constant row");
                    return;
                }

                var rr = new Row
                {
                    indices = nz.Select(x => x.Key).ToArray(),
                    values = nz.Select(x => x.Value).ToArray(),
                    sense = ">",
                    rhs = r.rhs
                };
                if (nz.Any(x => x.Key >= n))
                    recourse.Add(rr);
                else
                    master.Add(rr);
            }

            foreach (var r in o.rows)
                foreach (var rr in GE(r))
                    Convert(rr);
            foreach (var mp in maps)
                if (mp.weights.Sum() > mp.upper)
                    master.Add(new Row { indices = mp.bits, values = mp.weights.Select(x => -x).ToArray(), sense = ">", rhs = -mp.upper });
            for (int k = 0; k < ci.Length; k++)
                if (o.upper[ci[k]].HasValue)
                    recourse.Add(new Row { indices = new[] { n + k }, values = new[] { -1.0 }, sense = ">", rhs = -o.upper[ci[k]].Value });
            var p = new Prepared
            {
                name = o.name,
                original_model = Path.GetFullPath(input),
                mapping = maps.ToArray(),
                continuous = ci,
                f = fs.ToArray(),
                c = ci.Select(j => o.cost[j]).ToArray(),
                master = master.ToArray(),
                recourse = recourse.ToArray(),
                cutoff_upper = ub,
                objective_constant = o.objective_constant
            };
            Save(Path.Combine(output, "before_fixed_coordinates.json"), p);
            RemoveForcedCoordinates(p, output);
            n = p.f.Length;
            bool found = false;
            foreach (double eps in new[]
            {
                .001,
                .000001,
                0.0
            }

            )
            {
                using var c = new Cplex();
                Setup(c, 30);
                var y = c.NumVarArray(n, eps, 1 - eps);
                var x = c.NumVarArray(ci.Length, 0, double.MaxValue);
                var all = y.Concat(x).ToArray();
                AddRows(c, all, p.master.Concat(p.recourse));
                c.AddMinimize(c.ScalProd(all, p.f.Concat(p.c).ToArray()));
                if (c.Solve())
                {
                    p.CY = c.GetValues(y);
                    p.coreX = c.GetValues(x);
                    p.epsilon = eps;
                    found = true;
                    break;
                }
            }

            if (!found)
                throw new Exception("No feasible original-relaxation reference point");
            Save(Path.Combine(output, "prepared.json"), p);
        }

        static void RemoveForcedCoordinates(Prepared p, string output)
        {
            int oldn = p.f.Length;
            var fixedBits = new Dictionary<int, int>();
            var proofs = new List<object>();
            bool changed = true;
            while (changed)
            {
                changed = false;
                for (int ri = 0; ri < p.master.Length; ri++)
                {
                    var r = p.master[ri];
                    double rhs = r.rhs;
                    var terms = new List<(int j, double v)>();
                    for (int k = 0; k < r.indices.Length; k++)
                    {
                        int j = r.indices[k];
                        double v = r.values[k];
                        if (fixedBits.TryGetValue(j, out int b))
                            rhs -= v * b;
                        else
                            terms.Add((j, v));
                    }

                    double maximum = terms.Where(t => t.v > 0).Sum(t => t.v);
                    if (rhs == maximum)
                    {
                        foreach (var t in terms)
                        {
                            if (t.v == 0)
                                continue;
                            int value = t.v > 0 ? 1 : 0;
                            fixedBits.Add(t.j, value);
                            proofs.Add(new { row = ri, bit = t.j, value, exactResidualRhs = rhs, exactMaximum = maximum });
                            changed = true;
                        }
                    }
                }
            }

            var keep = Enumerable.Range(0, oldn).Where(j => !fixedBits.ContainsKey(j)).ToArray();
            var index = keep.Select((j, k) => (j, k)).ToDictionary(t => t.j, t => t.k);
            Row[] ConvertRows(Row[] rows)
            {
                var result = new List<Row>();
                foreach (var r in rows)
                {
                    double rhs = r.rhs;
                    var indices = new List<int>();
                    var values = new List<double>();
                    for (int k = 0; k < r.indices.Length; k++)
                    {
                        int j = r.indices[k];
                        double v = r.values[k];
                        if (j < oldn && fixedBits.TryGetValue(j, out int b))
                            rhs -= v * b;
                        else
                        {
                            indices.Add(j < oldn ? index[j] : keep.Length + j - oldn);
                            values.Add(v);
                        }
                    }

                    if (indices.Count == 0)
                    {
                        if (rhs > 0)
                            throw new Exception("Contradictory fixed-coordinate row");
                        continue;
                    }

                    result.Add(new Row { indices = indices.ToArray(), values = values.ToArray(), rhs = rhs, sense = r.sense });
                }

                return result.ToArray();
            }

            p.master = ConvertRows(p.master);
            p.recourse = ConvertRows(p.recourse);
            p.objective_constant += fixedBits.Sum(t => p.f[t.Key] * t.Value);
            p.f = keep.Select(j => p.f[j]).ToArray();
            foreach (var m in p.mapping)
            {
                var b = new List<int>();
                var w = new List<double>();
                for (int k = 0; k < m.bits.Length; k++)
                {
                    int j = m.bits[k];
                    if (fixedBits.TryGetValue(j, out int value))
                        m.offset += m.weights[k] * value;
                    else
                    {
                        b.Add(index[j]);
                        w.Add(m.weights[k]);
                    }
                }

                m.bits = b.ToArray();
                m.weights = w.ToArray();
            }

            Save(Path.Combine(output, "fixed_coordinates.json"), new { originalDimension = oldn, newDimension = keep.Length, fixedBits, proofs });
        }

#if !NETWORK_BASELINE
        static Generic.Instance Instance(Prepared p)
#else
        public static Generic.Instance Instance(Prepared p)
#endif
        {
            int n = p.f.Length, m = p.c.Length;
            var block = new Generic.Block(m, n, p.recourse.Length)
            {
                P = 1,
                c = p.c,
                f = p.f
            };
            for (int i = 0; i < p.recourse.Length; i++)
            {
                var r = p.recourse[i];
                block.b[i] = r.rhs;
                for (int k = 0; k < r.indices.Length; k++)
                {
                    int j = r.indices[k];
                    if (j < n)
                        block.B.Add(i, j, r.values[k]);
                    else
                        block.A.Add(i, j - n, r.values[k]);
                }
            }

            var d = new Mat(p.master.Length, n);
            for (int i = 0; i < p.master.Length; i++)
                for (int k = 0; k < p.master[i].indices.Length; k++)
                    d.Add(i, p.master[i].indices[k], p.master[i].values[k]);
            var a = new Generic.Instance
            {
                BV = Enumerable.Range(0, n).ToArray(),
                CV = Enumerable.Range(0, m).ToArray(),
                CR = Enumerable.Range(0, p.recourse.Length).ToArray(),
                Blocks = new[]
                {
                    block
                },
                D = d,
                d = p.master.Select(r => r.rhs).ToArray(),
                f = p.f,
                ObjectiveConstant = p.objective_constant,
                ExactOraclePoints = true,
                Name = p.name,
                SName = "PublishedSNDlib",
                CY = p.CY
            };
            a.Reset();
            return a;
        }

#if NetExp_MIPLIB_Lp
        static void Run(string prepared, string config, double limit, string output)
#else
        static void Run(string prepared, string config, double limit, string output, bool configOnly = false)
#endif
        {
            var q = Read<Settings>(config);
#if NetExp_MIPLIB_Lp
            if (q.method != "Lp" && q.method != "RNm-D")
                throw new Exception("Only deepest Lp and normalized diagonal Riemannian authorized");
#else
            if (q.method != "RNm-D" || q.HMax != 10 || q.CPBMax != 10 || q.maxCond != 1000)
                throw new Exception("Only frozen p-med RC profile is allowed in this binary; unchanged Lp uses original binary");
#endif
            var data = Read<Prepared>(prepared);
            var a = Instance(data);
#if NetExp_MIPLIB_Lp
            var p = FlcapPaperConfig.Create(q.method, "paper_text");
#else
            a.MasterRandomSeed = 20260930;
            var p = Program_UFLP.ConfigureParams(CT.RiemannNorm, a);
            ExperimentParameterProfiles.Apply(ExperimentProblem.UFLP, CT.RiemannNorm, p, 0, 1);
            p.SR = SR.GPL;
#endif
            p.Tlim = limit;
#if NetExp_MIPLIB_Lp
            p.HMax = q.HMax;
            p.CPBMax = q.CPBMax;
            p.CY = a.CY;
            p.TSKP = true;
            p.TSPOC = false;
#else
            p.Conv = .001;
            p.HMax = 10;
            p.CPBMax = 10;
            p.SSize = 1;
#endif
            p.Scale = Scale.Mean;
#if NetExp_MIPLIB_Lp
            p.ReSol = true;
            p.RiemannMaxCond = q.maxCond;
#else
            p.ReSol = false;
#endif
            p.ExactLazyCheck = true;
#if NETWORK_SEED
            p.WFS = 0;
            p.RooNI = 0;
            p.RooG = 0;
            p.GCW = .1;
            p.TSKP = false;
            p.DiagRiemann = p.DirectDiagonalRiemann = p.NormalizeRiemannHistoryNormals = true;
            p.RiemannLambda = 1;
            p.RiemannMaxCond = 1000;
            p.CY = a.CY;
#endif
            using (var c = new Cplex())
            {
                Setup(c, limit);
#if NETWORK_SEED
                c.SetParam(Cplex.Param.RandomSeed, 20260930);
#endif
                MechanismAudit.ActualRandomSeed = c.GetParam(Cplex.Param.RandomSeed);
            }

            var cfg = JsonSerializer.SerializeToNode(p).AsObject();
            cfg["method"] = q.method;
#if NetExp_MIPLIB_Lp
            cfg["configuration_id"] = q.id;
#else
            cfg["configuration_id"] = "RNm-D_pmed_H10K10";
            cfg["profile"] = "pmedian_full_20261023";
#endif
            cfg["variables"] = a.BV.Length;
            cfg["blocks"] = 1;
            cfg["solverIntegralityTolerance"] = 1e-9;
            cfg["exactOraclePoints"] = true;
            cfg["cachePointEquality"] = "exact";
            cfg["objectiveConstant"] = data.objective_constant;
#if NetExp_MIPLIB_Lp
            cfg["fractionalDepth"] = 5;
#else
            cfg["fractionalDepth"] = 0;
#endif
            cfg["threads"] = 1;
#if NetExp_MIPLIB_Lp
            cfg["randomSeed"] = 202009243;
            cfg["problem"] = "SNDlib_original_LP_exact_binary_encoding";
#else
            cfg["randomSeed"] = 20260930;
            cfg["route"] = p.SR.ToString();
            cfg["scale"] = p.Scale.ToString();
            cfg["problem"] = "published_original_LP_exact_binary_encoding";
#endif
            File.WriteAllText(Path.Combine(output, "effective_config.json"), cfg.ToJsonString(new JsonSerializerOptions { WriteIndented = true }));
#if NETWORK_SEED
            if (configOnly)
                return;
#endif
            MechanismAudit.Start(a.Name, q.method, p);
#if NetExp_MIPLIB_Lp
            if (q.method != "Lp")
                MechanismAudit.Emit("metric_initial", new { dimension = a.BV.Length + 1, identity = true, lambda = 1 });
            var sol = BBC.Solve(a, p, 5);
#else
            MechanismAudit.Emit("metric_initial", new { dimension = a.BV.Length + 1, identity = true, lambda = 1 });
            var sol = BBC.Solve(a, p, 0);
#endif
            MechanismAudit.Finish(sol);
            StopPolicy.Finish(output);
            Save(Path.Combine(output, "solution.json"), new { sol.Time, sol.ValidationStatus, sol.HitTimeLimit, sol.MasterObjectiveValue, sol.ValidationGap, sol.Y, sol.E, Objective = MechanismAudit.Finite(sol.ObjectiveValue), Gap = MechanismAudit.Finite(sol.Gap), Bound = MechanismAudit.Finite(sol.BestBound) });
            if (sol.ValidationStatus != "Validated" && sol.ValidationStatus != "NoIncumbent")
                throw new Exception("Terminal solver validation failed");
        }

        static void Probe(string prepared, string point, string output)
        {
            var a = Instance(Read<Prepared>(prepared));
            var y = Read<double[]>(point);
            var results = new List<object>();
            foreach (double floor in new[]
            {
                0.0,
                1e-6
            }

            )
            {
                var z = y.Select(v => v <= floor ? floor : v).ToArray();
                using var ps = new PSep(a, 0, true, z, 30);
                var sol = ps.Separate(z, 1, out var rc, true);
                var ci = sol.ToCInf(a, 0);
                results.Add(new { floor, status = ps.LastStatus.ToString(), objective = sol.YObjValue, ci.E, ci.Y, ci.RHS, lhsAtOriginal = ci.LHS(y, 0), lhsAtOracle = ci.LHS(z, 0) });
            }

            Save(Path.Combine(output, "probe.json"), results);
        }

        public static int Main(string[] args)
        {
            string output = Path.GetFullPath(args[^1]);
            Directory.CreateDirectory(output);
            try
            {
#if !COMPACT_DIAGONAL
                if (args[0] == "probe")
#else
                if (args[0] == "storage-self-test")
                    MemoryStorageSelfTest.Run(output);
                else if (args[0] == "probe")
#endif
                    Probe(args[1], args[2], output);
                else if (args[0] == "witness")
                    Witness(args[1], output);
                else if (args[0] == "prepare")
                    Prepare(args[1], args[2], output);
#if NETWORK_SEED
                else if (args[0] == "config-only")
                    Run(args[1], args[2], double.Parse(args[3], System.Globalization.CultureInfo.InvariantCulture), output, true);
#endif
                else if (args[0] == "run")
                    Run(args[1], args[2], double.Parse(args[3], System.Globalization.CultureInfo.InvariantCulture), output);
                else
                    throw new Exception("Unknown mode");
                return 0;
            }
            catch (Exception e)
            {
                Save(Path.Combine(output, "failure.json"), new { error = e.ToString() });
                Console.Error.WriteLine(e);
                return 1;
            }
        }
    }
}
