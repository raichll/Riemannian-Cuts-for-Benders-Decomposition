#if PMEDIAN
namespace DBD
{
    using System;
    using System.IO;
    using System.Linq;
    using System.Collections.Generic;
    using System.Text.Json;
    using ILOG.CPLEX;
    using Exception = System.Exception;

    static class GroupedSnip
    {
        static double Diff(Generic.Benders.CInf a, Generic.Benders.CInf b)
        {
            double na = Math.Sqrt(a.E * a.E + a.Y.Sum(x => x * x)), nb = Math.Sqrt(b.E * b.E + b.Y.Sum(x => x * x));
            if (na == 0 || nb == 0)
                return double.MaxValue;
            return a.Y.Select((x, j) => Math.Abs(x / na - b.Y[j] / nb)).Append(Math.Abs(a.E / na - b.E / nb)).Append(Math.Abs(a.RHS / na - b.RHS / nb)).Max();
        }

        public static void Search(int k, List<Generic.Benders.CInf> pcs, List<Generic.Benders.CInf> selected, double[] y, double eta, double[] yp, double ep)
        {
            if (pcs.Count == 0)
                return;
            var classic = pcs[0];
            var diffs = selected.Select(c => Diff(classic, c)).ToArray();
            MechanismAudit.Emit("group_search", new { block = k, candidates = pcs.Count, returned = selected.Count, canonical_difference_from_initial_C = diffs, changed_from_initial_C = diffs.Count(d => d > 1e-8), classic_violation = classic.RHS - classic.LHS(y, eta), classic_euclidean_depth = classic.DistanceTo(y, eta, 2), returned_violation = selected.Select(c => c.RHS - c.LHS(y, eta)).ToArray(), returned_euclidean_depth = selected.Select(c => c.DistanceTo(y, eta, 2)).ToArray(), projected_y_l2 = Math.Sqrt(yp.Select((v, j) => (v - y[j]) * (v - y[j])).Sum()), projected_eta_change = ep - eta });
        }
    }
}
#endif

namespace DBD
{
    using System;
    using System.Collections.Generic;
    using System.Diagnostics;
    using System.Globalization;
    using System.IO;
    using System.Linq;
    using System.Text.Json;
    using ILOG.CPLEX;

    // Independent diagnostic experiment. No production source is modified.
    static class MechanismAudit
    {
#if !PROFILE_SEED
        public static int ActualRandomSeed = 202009243;
#endif
        static readonly string Dir = Environment.GetEnvironmentVariable("DBD_AUDIT_DIR");
        public static bool Enabled => !string.IsNullOrEmpty(Dir);
        public static bool Full => Enabled && Environment.GetEnvironmentVariable("DBD_AUDIT_DETAIL") != "0";
        public static bool MetricGeneration => Environment.GetEnvironmentVariable("DBD_AUDIT_GEN") != "E";
        public static bool MetricRanking => Environment.GetEnvironmentVariable("DBD_AUDIT_RANK") != "E";

#if !FLACP_C
        static StreamWriter masterCuts;
#endif
        static StreamWriter events, candidates, submitted, returned, initial;
        static long returnedCount, initialCount;
        static double[] masterY, masterE;
        static readonly Dictionary<Generic.Benders.CInf, long> returnIds = new Dictionary<Generic.Benders.CInf, long>();
        static BinaryWriter normals;
        static readonly Stopwatch clock = new Stopwatch();
        static readonly Dictionary<Generic.Benders.CInf, int> blocks = new Dictionary<Generic.Benders.CInf, int>();
        static readonly List<Tuple<int, Generic.Benders.CInf>> exactPending = new List<Tuple<int, Generic.Benders.CInf>>();
        public static long Call, Pool, CandidateCount, EligibleCount, RankedPools, BindingPools, DifferentSets, DifferentOrders;
        public static long UserSubmitted, LazySubmitted, SeparationCalls, ProjectionCalls;
        public static long AllOracleCalls;
        public static double AllOracleSeconds;
        public static int LastAdded;
        public static double SeparationSeconds, ProjectionSeconds, MetricUpdateSeconds, MetricObjectiveSeconds, RankingSeconds, DiagnosticSeconds, CallbackSeconds;
        static string callbackType = "unknown";
        static double nextInfo;
        public static object Finite(double x) => double.IsFinite(x) && Math.Abs(x) < 1e75 ? (object)x : null;
        static double Seconds(long start) => (Stopwatch.GetTimestamp() - start) / (double)Stopwatch.Frequency;
        public static long Tick() => Stopwatch.GetTimestamp();
        public static void Start(string instance, string method, ParameterSet p)
        {
            if (!Enabled)
                return;
            Directory.CreateDirectory(Dir);
            events = Writer("events.jsonl");
            if (Full)
            {
#if !FLACP_C
                masterCuts = Writer("master_cuts.jsonl");
#endif
                candidates = Writer("candidates.csv");
                candidates.WriteLine("pool,callback,block,index,euc_depth,metric_depth,euc_rank,metric_rank,selected,projection_normal_offset,master_normal_offset,normal_dim");
                submitted = Writer("submitted.csv");
                submitted.WriteLine("callback,type,block,origin,rhs,normal_offset,normal_dim,return_id");
                returned = Writer("returned.csv");
                returned.WriteLine("return_id,callback,type,block,origin,rhs,separation_violation,master_violation,passes_violation_check,time_expired,normal_offset,normal_dim");
                initial = Writer("initial.csv");
                initial.WriteLine("block,rhs,normal_offset,normal_dim");
                normals = new BinaryWriter(new FileStream(Path.Combine(Dir, "normals.f64"), FileMode.CreateNew, FileAccess.Write, FileShare.Read));
            }

            // Preserve the production exact-check setting.
            if (int.TryParse(Environment.GetEnvironmentVariable("DBD_AUDIT_KEEP"), out int keep))
                p.CPBMax = keep;
            clock.Start();
#if PROFILE_SEED
            Emit("config", new { instance, method, generation = MetricGeneration ? "D" : "E", ranking = MetricRanking ? "D" : "E", detail = Full, p.Tlim, p.Conv, p.HMax, p.CPBMax, p.SSize, p.RooNI, p.RooG, p.WFS, p.GCW, p.GSw, p.ReSol, p.CompInf, p.TSKP, p.ExactLazyCheck, p.RiemannLambda, p.RiemannMaxCond, p.NormalizeRiemannHistoryNormals, p.DiagRiemann, p.DirectDiagonalRiemann, p.InPOC, p.TSPOC, p.Scale, p.SR, p.CT, threads = 1, randomSeed = 20260930 });
#else
            Emit("config", new { instance, method, generation = MetricGeneration ? "D" : "E", ranking = MetricRanking ? "D" : "E", detail = Full, p.Tlim, p.Conv, p.HMax, p.CPBMax, p.SSize, p.RooNI, p.RooG, p.WFS, p.GCW, p.GSw, p.ReSol, p.CompInf, p.TSKP, p.ExactLazyCheck, p.RiemannLambda, p.RiemannMaxCond, p.NormalizeRiemannHistoryNormals, p.DiagRiemann, p.DirectDiagonalRiemann, p.InPOC, p.TSPOC, p.Scale, p.SR, p.CT, threads = 1, randomSeed = ActualRandomSeed });
#endif
        }

        static StreamWriter Writer(string name) => new StreamWriter(new FileStream(Path.Combine(Dir, name), FileMode.CreateNew, FileAccess.Write, FileShare.Read), System.Text.Encoding.UTF8, 65536);
        public static void Emit(string type, object value)
        {
            if (!Enabled || events == null)
                return;
            long start = Tick();
            events.WriteLine(JsonSerializer.Serialize(new { type, time = clock.Elapsed.TotalSeconds, callback = Call, value }));
            DiagnosticSeconds += Seconds(start);
        }

        public static void Enter(string type, double bound, double incumbent, long depth)
        {
            if (!Enabled)
                return;
            callbackType = type;
            Call++;
            exactPending.Clear();
            blocks.Clear();
            returnIds.Clear();
            masterY = masterE = null;
            if (Full)
                Emit("callback", new { kind = type, bound = Finite(bound), incumbent = Finite(incumbent), depth });
        }

        public sealed class CallbackScope : IDisposable
        {
            readonly long start = Tick();
            readonly long before = UserSubmitted + LazySubmitted;
            public void Dispose()
            {
                Cost("callback", start);
                if (Full)
                    Emit("callback_end", new { kind = callbackType, submitted = UserSubmitted + LazySubmitted - before, seconds = Seconds(start) });
            }
        }

        public static void Point(double[] y, double[] e, double[] separationY, double[] separationE)
        {
            if (!Full)
                return;
            long start = Tick();
            masterY = y.ToArray();
            masterE = e.ToArray();
            DiagnosticSeconds += Seconds(start);
            Emit("point", new { masterY, masterE, separationY, separationE });
        }

        public static void Initial(List<Generic.Benders.CInf>[] cuts, double scale)
        {
            if (!Full)
                return;
            cuts ??= Array.Empty<List<Generic.Benders.CInf>>();
            long start = Tick();
            for (int k = 0; k < cuts.Length; k++)
                if (cuts[k] != null)
                    foreach (var ci in cuts[k])
                    {
                        initial.WriteLine($"{k},{F(ci.RHS)},{Normal(ci)},{ci.Y.Length + 1}");
#if !FLACP_C
                        masterCuts.WriteLine(JsonSerializer.Serialize(new { phase = "initial", callback = 0, block = k, etaCoefficient = ci.E, yCoefficients = ci.Y, rhs = ci.RHS, sense = ">=", objectiveScale = scale }));
#endif
                        initialCount++;
                    }

            DiagnosticSeconds += Seconds(start);
            Emit("initial", new { count = initialCount, scale });
        }

        public static void Returned(int k, Generic.Benders.CInf ci, double[] y, double e, double cv, string origin, bool expired)
        {
            if (!Full || ci == null)
                return;
            long start = Tick();
            long id = ++returnedCount;
            returnIds[ci] = id;
            double violation = ci.RHS - ci.LHS(y, e);
            double masterViolation = masterY == null ? double.NaN : ci.RHS - ci.LHS(masterY, masterE[k]);
            returned.WriteLine($"{id},{Call},{callbackType},{k},{origin},{F(ci.RHS)},{F(violation)},{F(masterViolation)},{(violation > cv ? 1 : 0)},{(expired ? 1 : 0)},{Normal(ci)},{ci.Y.Length + 1}");
            DiagnosticSeconds += Seconds(start);
        }

        public sealed class OracleScope : IDisposable
        {
            readonly long start = Tick();
            public void Dispose()
            {
                if (Enabled)
                {
                    AllOracleCalls++;
                    AllOracleSeconds += Seconds(start);
                }
            }
        }

        public static void Stage(int k, Generic.Benders.CInf ci)
        {
            if (Enabled)
                blocks[ci] = k;
        }

        public static void Exact(int k, Generic.Benders.CInf ci)
        {
            if (!Enabled)
                return;
            var clone = ci.Clone();
            if (returnIds.TryGetValue(ci, out long id))
                returnIds[clone] = id;
            exactPending.Add(Tuple.Create(k, clone));
        }

        static long Normal(Generic.Benders.CInf ci)
        {
            long offset = normals.BaseStream.Position;
            normals.Write(ci.E);
            foreach (double x in ci.Y)
                normals.Write(x);
            return offset;
        }

        static string F(double x) => x.ToString("R", CultureInfo.InvariantCulture);
        public static void Submitted(int n, IReadOnlyList<Generic.Benders.CInf> cuts)
        {
            if (!Enabled)
                return;
            n = LastAdded;
            if (callbackType == "user")
                UserSubmitted += n;
            else
                LazySubmitted += n;
            if (Full)
            {
                long start = Tick();
                foreach (var ci in cuts)
                    WriteSubmitted(blocks.TryGetValue(ci, out int k) ? k : -1, ci, "guided");
                foreach (var entry in exactPending)
                    WriteSubmitted(entry.Item1, entry.Item2, "exact_fallback");
                DiagnosticSeconds += Seconds(start);
                Emit("submitted", new { kind = callbackType, count = n, guided = cuts.Count, exact = exactPending.Count });
                long flushStart = Tick();
#if !FLACP_C
                masterCuts.Flush();
#endif
                submitted.Flush();
                returned.Flush();
                initial.Flush();
                normals.Flush();
                events.Flush();
                DiagnosticSeconds += Seconds(flushStart);
            }

            exactPending.Clear();
        }

        static void WriteSubmitted(int k, Generic.Benders.CInf ci, string origin)
        {
            long offset = Normal(ci);
#if !FLACP_C
            masterCuts.WriteLine(JsonSerializer.Serialize(new { phase = "callback", callback = Call, kind = callbackType, block = k, origin, etaCoefficient = ci.E, yCoefficients = ci.Y, rhs = ci.RHS, sense = ">=", masterY, masterE }));
#endif
            long id = returnIds.TryGetValue(ci, out long rid) ? rid : -1;
            submitted.WriteLine($"{Call},{callbackType},{k},{origin},{F(ci.RHS)},{offset},{ci.Y.Length + 1},{id}");
        }

        public static void Ranking(int k, List<Generic.Benders.CInf> pool, List<Generic.Benders.CInf> masterPool, List<double> euc, List<double> metric, List<int> eo, List<int> mo, int keep, int generated)
        {
            if (!Enabled)
                return;
            Pool++;
            RankedPools++;
            CandidateCount += generated;
            EligibleCount += pool.Count;
            if (keep < pool.Count)
                BindingPools++;
            if (!eo.Take(keep).OrderBy(x => x).SequenceEqual(mo.Take(keep).OrderBy(x => x)))
                DifferentSets++;
            if (!eo.Take(keep).SequenceEqual(mo.Take(keep)))
                DifferentOrders++;
            if (!Full)
                return;
            long start = Tick();
            var chosen = new HashSet<int>((MetricRanking ? mo : eo).Take(keep));
            for (int i = 0; i < pool.Count; i++)
                candidates.WriteLine($"{Pool},{Call},{k},{i},{F(euc[i])},{F(metric[i])},{eo.IndexOf(i)},{mo.IndexOf(i)},{(chosen.Contains(i) ? 1 : 0)},{Normal(pool[i])},{Normal(masterPool[i])},{pool[i].Y.Length + 1}");
            DiagnosticSeconds += Seconds(start);
        }

        public static void Metric(Generic.Benders.RiemannianMetric metric)
        {
            if (!Full || metric == null)
                return;
#if !FULL_TRACE
            if (Call > 10 && Call % 20 != 0)
                return;
#else
            // This isolated NDR batch archives every post-update metric state.
#endif
            long start = Tick();
            var diag = metric.GetDiagonal(metric.GetDimension());
            double min = diag.Min();
            var projectionWeights = diag.Select(x => Math.Min(x / min, metric.MaxCondition)).ToArray();
            DiagnosticSeconds += Seconds(start);
            Emit("metric", new { updates = metric.UpdateCount, diag, projectionWeights, clipCount = diag.Count(x => x / min > metric.MaxCondition) });
        }

        public static void Inner(int block, int step, double ub, double lb, double gap, bool terminate, int budget)
        {
            if (Full)
#if FLACP_C
                Emit("inner", new { block, step, upperDistance = Finite(ub), upperMetric = StopPolicy.Consistent ? "effective_inverse_diagonal" : "euclidean", projectionLower = Finite(lb), stoppingGap = Finite(gap), terminate, budget });
#else
                Emit("inner", new { block, step, upperDistance = Finite(ub), upperMetric = MetricGeneration ? "effective_projection_matrix" : "euclidean", projectionLower = Finite(lb), stoppingGap = Finite(gap), terminate, budget });
#endif
        }

        public static void Single(int k, Generic.Benders.CInf ci, double[] y, double e, Generic.Benders.RiemannianMetric metric, double[] f)
        {
            if (!Enabled)
                return;
            long start = Tick();
            double ed = ci.DistanceTo(y, e, 2);
            double md = metric != null ? ci.DistanceToRiemannian(y, e, metric, 2) : ed;
            var canonical = ci.Clone();
            canonical.RemoveF(canonical.E > 0 ? 1 : 0, f);
            // Diagnostic scoring above is not part of the solver's selection cost.
            DiagnosticSeconds += Seconds(start);
            Ranking(k, new List<Generic.Benders.CInf> { ci }, new List<Generic.Benders.CInf> { canonical }, new List<double> { ed }, new List<double> { md }, new List<int> { 0 }, new List<int> { 0 }, 1, 1);
        }

        public static void Cost(string kind, long start)
        {
            if (!Enabled)
                return;
            double t = Seconds(start);
            switch (kind)
            {
                case "separate":
                    SeparationSeconds += t;
                    SeparationCalls++;
                    break;
                case "project":
                    ProjectionSeconds += t;
                    ProjectionCalls++;
                    break;
                case "metric":
                    MetricUpdateSeconds += t;
                    break;
                case "objective":
                    MetricObjectiveSeconds += t;
                    break;
                case "ranking":
                    RankingSeconds += t;
                    break;
                case "callback":
                    CallbackSeconds += t;
                    break;
            }
        }

        public static void Finish(Solution s)
        {
            if (!Enabled)
                return;
            Emit("final", new { s.Time, objective = Finite(s.ObjectiveValue), bound = Finite(s.BestBound), gap = Finite(s.Gap), s.ValidationStatus, s.FinalValidationTime, s.SolverStatus, s.HitTimeLimit, s.ExactCheckCalls, s.ExactCheckCuts, s.ExactCheckTime, Call, Pool, CandidateCount, EligibleCount, RankedPools, BindingPools, DifferentSets, DifferentOrders, UserSubmitted, LazySubmitted, returnedCount, initialCount, SeparationCalls, ProjectionCalls, SeparationSeconds, ProjectionSeconds, AllOracleCalls, AllOracleSeconds, MetricUpdateSeconds, MetricObjectiveSeconds, RankingSeconds, DiagnosticSeconds, CallbackSeconds });
#if !FLACP_C
            masterCuts?.Dispose();
#endif
            candidates?.Dispose();
            submitted?.Dispose();
            returned?.Dispose();
            initial?.Dispose();
            normals?.Dispose();
            events?.Dispose();
            events = null;
        }

        public sealed class Progress : Cplex.MIPInfoCallback
        {
            public override void Main()
            {
                if (clock.Elapsed.TotalSeconds < nextInfo)
                    return;
                nextInfo = clock.Elapsed.TotalSeconds + 1;
                Emit("progress", new { bound = Finite(GetBestObjValue()), incumbent = HasIncumbent() ? Finite(GetIncumbentObjValue()) : null, gap = HasIncumbent() ? Finite(GetMIPRelativeGap()) : null, nodes = GetNnodes64(), remaining = GetNremainingNodes64() });
                events.Flush();
            }
        }
    }
}

#if COMPACT_DIAGONAL
namespace DBD
{
    using System;
    using System.IO;
    using System.Linq;
    using System.Reflection;
    using System.Text.Json;

    static class MemoryStorageSelfTest
    {
        static void Same(double a, double b)
        {
            if (BitConverter.DoubleToInt64Bits(a) != BitConverter.DoubleToInt64Bits(b))
                throw new Exception("Storage numerical mismatch");
        }

        static void Compare(Generic.Benders.RiemannianMetric a, Generic.Benders.RiemannianMetric b, int n)
        {
            var v = Enumerable.Range(0, n).Select(i => (i - 3) * .17).ToArray();
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    Same(a.GetM(i, j), b.GetM(i, j));
            var x = a.ComputeMv(v);
            var y = b.ComputeMv(v);
            for (int i = 0; i < n; i++)
                Same(x[i], y[i]);
            Same(a.ComputeNormSquared(v), b.ComputeNormSquared(v));
            var da = a.GetDiagonal(n);
            var db = b.GetDiagonal(n);
            for (int i = 0; i < n; i++)
            {
                Same(da[i], db[i]);
                Same(1.0 / Math.Min(1000, da[i] / da.Min()), 1.0 / Math.Min(1000, db[i] / db.Min()));
            }

            if (a.UpdateCount != b.UpdateCount)
                throw new Exception("Update count mismatch");
        }

        public static void Run(string output)
        {
            int checks = 0;
            foreach (bool normalized in new[]
            {
                true,
                false
            }

            )
                foreach (double violationScale in new[]
                {
                    0.0,
                    1.0
                }

                )
                {
                    var dense = new Generic.Benders.RiemannianMetric(9)
                    {
                        StoreDiagonalOnly = true,
                        DiagonalOnly = true,
                        NormalizeHistoryNormals = normalized,
                        ViolationScale = violationScale
                    };
                    var vector = new Generic.Benders.RiemannianMetric(9, 1, true)
                    {
                        DiagonalOnly = true,
                        NormalizeHistoryNormals = normalized,
                        ViolationScale = violationScale
                    };
                    Compare(dense, vector, 9);
                    checks++;
                    for (int k = 0; k < 40; k++)
                    {
                        var cut = new Generic.Benders.CInf(k % 4 == 0 ? 0 : 1, Enumerable.Range(0, 8).Select(j => Math.Sin(k * 11 + j * 3)).ToArray(), k, true);
                        dense.Update(cut, k * .11);
                        vector.Update(cut, k * .11);
                        Compare(dense, vector, 9);
                        checks++;
                    }

                    dense.Decay(.73);
                    vector.Decay(.73);
                    Compare(dense, vector, 9);
                    checks++;
                    dense.Reset();
                    vector.Reset();
                    Compare(dense, vector, 9);
                    checks++;
                }

            GC.Collect();
            long start = GC.GetAllocatedBytesForCurrentThread();
            var big = new Generic.Benders.RiemannianMetric(17881, 1, true)
            {
                DiagonalOnly = true
            };
            long bytes = GC.GetAllocatedBytesForCurrentThread() - start;
            var m = typeof(Generic.Benders.RiemannianMetric).GetField("M", BindingFlags.NonPublic | BindingFlags.Instance);
            if (m.GetValue(big) != null || bytes > 1024 * 1024 || big.GetM(17880, 17880) != 1 || big.GetM(0, 17880) != 0)
                throw new Exception("Large dimension not linear storage");
            checks++;
            File.WriteAllText(Path.Combine(output, "storage_self_test.json"), JsonSerializer.Serialize(new { passed = true, checks, bitwise_identical_dense_diagonal = true, large_dimension = 17881, large_constructor_allocated_bytes = bytes, old_single_dense_payload_bytes = 8L * 17881 * 17881, full_matrix_not_allocated = true, projection_coefficients_identical = true }));
        }
    }
}
#endif
