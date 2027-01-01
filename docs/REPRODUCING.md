# Experimental protocol and data dictionary

[Overview](../README.md) · [Launcher](../run.py) · [Input derivation](../evidence/README.md) · [Automated reproduction](../.github/workflows/reproduce.yml)

## Output layout

Run `python run.py --out build/full` from the project root. Paths below are relative to that new output directory. A failed run leaves its logs in place. Inspect the tail of the named log, correct the cause and select another output directory. A successful run creates `run.json` last. Assertions must remain active.

| Directory or file | Meaning |
|---|---|
| results/ | Thirteen regenerated JSON files for tracking, integer comparisons, replay and ablation |
| rolling/ | Full value vectors, periods, small graphs, unrestricted-history tests and descriptive approximations |
| contacts/ | Seven legal graphs, complete budgets for three graphs, rate tests and validation counts |
| evidence/ | Input actually supplied to the two data-driven ablations |
| diagnostics/ | Matched ablations and final-hold pairs in separate CSV files |
| tables/ | Twelve CSV tables. Column names and exact fractions are preserved |
| figures/ | Six pairs of PDF and SVG plots built from the current tables |
| logs/ | One log per stage, including the interval certificate and integer potential test |
| run.json | Completion status, Python and library versions, available commit ID, manifest digest and output hashes |

The launcher checks [input hashes](../checksums.json) before computation. It starts each executable in a separate process so two independent modules named independent.py cannot shadow each other. Reference values are comparison targets. Every trajectory and state vector is recomputed. Change the model in a separate development copy, keeping baseline comparisons visible. A changed model can legitimately fail a frozen reference check.

Integer quantities, byte strings, rational strings, counters and state supports must agree exactly. JSON binary64 quantities in the tracking suite use absolute tolerance 1e-9 and relative tolerance zero. The wire audit also checks forecast and bridge reconstructions within 1e-12 and quantization errors within a half-bin plus 1e-10. The output tables must match the stored CSV bytes. Replay choice duration in nanoseconds and the corresponding timing summary are excluded from reference comparisons. PDF metadata, logs, hardware timings, descriptive rate searches and system versions can vary. For a quick integrity test, use the separate input-only switch described in the README.

## Model conventions

A batch reveals all its symbols before its first slot. Every future string remains possible. A legal word records the complete output pattern, including silence. One non-silent slot costs one. A fixed mask specifies occupancy only. Truthful reports reveal their designated coordinates. Free recoding permits other symbols in the same paid alphabet. A general legal graph may give a command several allowed paid letters. Every comparison needs a specified graph and terminal rule.

Under ordinary closure the link stops after batch N. Under rolling deadlines, command i must be known by the end of min(i+D,N). D counts later releases, independently of channel latency. A charged heartbeat adds one date after N with no arrival and two possibilities, silence or a prescribed paid letter. Decode all unresolved bits by that date and respect any earlier deadlines.

## E1 · Physical deadlines

[Tree checks](../experiments/tracking/tree.py) compare the ordered cross-time test with backward intersection of reachable intervals. Seed 250713 generates 3,000 cases with 2–7 histories, 2–7 dates, speeds and tolerances in 1–6, initial state zero and integer targets from -7 to 7. Both tests accept 709 cases. The pairwise test includes self-pairs. With speed one and tolerance one, target samples (0,1,2,-1) and (0,0,0,-3) overlap at equal times. The samples at times two and three force distinction by time one.

[Pulse table](../tables.py) uses amplitude 2, half-width 1.5, tolerance 1, slots 1 and 2, peak 3 and a unit second speed. A shift of the time origin leaves the cost unchanged. The first deadline is 3 minus the larger of 1/v and 3/4. For each of seven first speeds, all 256 truthful and 6,561 freely recoded four-input maps are tested. Equality with slot two is feasible. This enumeration includes both variable and constant occupancy patterns.

[Matched disturbances](../experiments/tracking/physics.py) use seed 820 and 128 traces with disturbance magnitude 1/5, speed 13/10 and local period 1/8. The reduced-speed nominal design has error 24/25 and starts at 113/55. The guaranteed sampled bound is 197/200. This upper bound does not prove that an infimum is attained at a zero-margin tolerance.

![Two deadlines relative to the available slots](E1_deadline.svg)

## E2 · Matched comparisons

The [integer recursion](../experiments/tracking/batch.py) counts old labels identifiable under budget b with n new batches left. At n=0 there is one label for b at least zero. Negative budgets have capacity zero. For a complete q-ary cube of dimension m, the multiplicity at cost j is binomial(m,j) times q to the power j. Weight the preceding capacities at b-j by those multiplicities, divide by q to the power m and take the floor at **each layer**. The first budget supporting one label is the optimum.

[Independent matching](../experiments/tracking/independent_batch.py) expands truthful projections into a bipartite graph. It tests 700 label counts and 28 reservation bounds. Direct enumeration of three sequential binary releases checks 16,384 policies and finds 2,187 lossless policies. Three simultaneous binary inputs instead allow a one-batch assignment with two reports.

In [the two-axis task](../reference/tables/E2_matched.csv), the fixed cost is 512 at N = 256. Causal costs at D = 0, 1, 255 are 256, 256, 123. For D = 1 the values at each number of pending pairs use disjoint sets of public words. Full vectors repeat with increment one after two steps. The [support-packing implementation](../experiments/tracking/rolling.py) cross-checks the first 128 budgets. Changing D shifts the playback date. Compare columns within a row for a scheduling saving.

For the ten-command graph, inputs 1–8 share silence and 16 paid letters. The last two inputs have silence and all 25 letters, including the first 16. With b paid slots in N batches the best fixed capacity is the floor of 2^b / 10^(N-b). The [table generator](../tables.py) checks this against the fixed recursion at every budget up to 256 batches. Causal outputs can select both a slot and a permitted letter.

## E3 · Expansion

For each nonempty input subset, divide its number of neighboring words by its size. The smallest ratio is the expansion. [Small-graph stress tests](../experiments/networks/independent.py) include the silent word and arbitrary subsets of four letters costing 1, 1, 2, 2. After relabeling inputs there are 927 feasible two- or three-input cases. Compare 8,361 integer capacities against integral network flow. Another [324 graph and capacity tests](../experiments/tracking/irregular.py) use seed 2901. The 11-input example has 22 words overall but the nine-point square has only 16 neighbors.

A separate [mask diagnostic](../experiments/certificates/discrete.py) considers three inputs, silence, two single-slot words and three two-slot words. Each input allows any nonempty subset of the six words. Of 43,680 input multisets, 438 are infeasible, 15,578 have expansion at least two, 9,001 are low-expansion with a feasible fixed mask and 18,663 are low-expansion with no feasible fixed mask. In the 9,001 comparable low-expansion cases the one-batch optima agree. This is a different graph family from the 927 cases above.

![Complete alphabets and the fraction of paid positions](E3_expansion.svg)

## E4 · Distinct contacts

[The graph checks](../experiments/networks/check_contacts.py) test 3,337 nonempty input subsets on seven finite graphs, 864 capacity cells against flow, 1,105 rational potential inequalities and 12 rate targets. They compute full rows for 256 horizons. Two single-group controls have 8 inputs with 16 paid letters or 10 inputs with 25 paid letters. The E2 nested graph combines the constraints. Their common linear benchmark is N/2. Two tight subsets at the same parameter count as one contact.

[The band certificate](../experiments/networks/contact.py) propagates lower and upper capacities on d = 2b - n with width 768. Below zero the capacity vanishes. At the upper boundary the lower continuation is zero, while the upper one uses the appropriate exponential bound, 4^(H+1) or 5^(H+1), for width H. The threshold must agree in both propagations or the width increases. The direct budget array checks the first 256 steps again. For N = 16,384 the three integer costs are 8,199, 8,198 and 8,206. The CSV records twice the excess to keep odd N integral. The figure samples powers of two for clarity. These finite curves cannot establish an asymptotic order.

![Finite excess on the two controls and the nested graph](E4_excess.svg)

## E5 · Finite delay and terminal charging

[The rolling suite](../experiments/networks/check_rolling.py) covers D = 1 through 4, both payload permissions and both terminal rules. The compared implementations use a [subset transform](../experiments/networks/rolling_exact.py) and [unordered history trees](../experiments/networks/tree_shapes.py). Each of the 81 raw vectors matches after expanding the latter back to all masks. This accounts for 1,973,655 nonempty state-horizon entries. Direct partitions check 7,605 entries for D up to 3. Uncompressed histories provide 84 further cases and 504 reservation masks. [Maximal-family unions](../experiments/certificates/periods.py) check the heartbeat subset of 1,710,423 entries. These counts overlap.

In states.npz each array is named d{D}_free{0 or 1}_tail{0 or 1}. Row n is the value with n ordinary releases remaining. Column S is a membership mask on the 2^D suffixes. Within each suffix the oldest bit is most significant. Column zero is unused and -1 denotes infeasibility. Load with NumPy and disabled pickling. For example, this reads the truthful D = 3 heartbeat comparison.

```python
import numpy as np
with np.load("reference/rolling/states.npz", allow_pickle=False) as arrays:
    v = arrays["d3_free0_tail1"]
    print(v[4, [15, 23]])                 # [3 4], same cardinality
    assert np.array_equal(v[13], np.where(v[6] < 0, -1, v[6] + 3))
```

A period row (j,p,r) means that the full vector at j+p has the same finite support as the vector at j, with increment r on every finite component. The limiting rate is r/p. The heartbeat terminal costs of a singleton and a pair are zero and one. At D=3 the truthful triple is (6,7,3) and the free triple is (5,5,2). The [integer potential test](../experiments/networks/price.py) excludes rate 2/5 for truthful transmission. At iteration 192 the largest component reaches 36, above the permitted 35. Without the terminal opportunity the binary ordinary budget is N for both payload classes.

![Binary heartbeat costs with three later releases allowed](E5_heartbeat.svg)

### Ordinary closure and minimum decoding allowances

[The fixed-delay check](../experiments/certificates/fixed_delay.py) compares two optimizations. The causal update keeps a set of possible pending suffixes. The fixed update keeps an entire family of sets, one family for a common remaining sequence of occupied masks. It prepends one mask for all observed branches. In both calculations a return of the entire normalized integer vector determines the rate and the finite-horizon increments. The code checks feasible support as well as finite entries.

The test suite uses two inputs and delays up to two. Of 144 incidence patterns, 16 lack any feasible fixed mask. In 88 there is no linear gain. In 16 the first gain occurs at zero and in 24 at one. A separate seven-paid-letter example needs two. See logs/fixed_delay.log for the exact rational comparisons and the four-vertex transition test. This is a small-instance implementation. The family space grows rapidly with delay.

## E6 · Nonlinear joint

[The interval certificate](../experiments/certificates/actuator.py) works with rational endpoints. [The joint calculation](../experiments/tracking/joint.py) cross-checks the three switched histories with two matrix evaluation methods and a separate gap-packing recursion. [The simulation](../experiments/tracking/simulate.py) and [the independent wire audit](../experiments/tracking/audit_replay.py) test sampled paths and packet logic. Continuous-time guarantees use the analytical enclosures.

### Parameters and time order

Both joints start at q = 0.207, velocity zero and drive 19.62 sin(q). For each joint, q' = v, v' = -19.62 sin(q) - 0.4v + u, and u' is (w-u)/0.05 clipped to ±48. The angle limit is 0.5 and command and drive magnitudes are at most 12. The leader is r = 0.207 + z with zero initial displacement, velocity and acceleration. Applying the operator (d/dt + 0.5) three times to z gives an innovation bounded in magnitude by 0.00375. Both |q2-r| and |q2-q1| must stay within 0.02.

The source uses a 50 ms grid and fixed local feedback. Initialization is charged. Ordinary generation dates lie on this grid and delivery takes 10–12 ms. The event engine uses integer ticks of one third of a microsecond. The codec takes microseconds. The leader has a piecewise constant innovation and closed-form propagation. Joint motion uses event-aligned fourth-order Runge–Kutta steps, nominally 2 ms. Five convergence tests also use 1 and 0.5 ms. The numerical maximum includes intermediate trial states at every right-hand-side evaluation. The equilibrium guarantee uses a separate continuous-time calculation. Decisions can use the current slot with no additional processing delay.

The [80-bit codec](../experiments/tracking/wire_codec.py) uses big-endian fields. Initialization carries a signed 32-bit angle index, a 32-bit zero generation time and unsigned 16-bit sequence zero. Each regular frame has a signed 32-bit angle index, an unsigned 16-bit gap in slots, a signed 16-bit velocity index and an unsigned 16-bit sequence. The steps are 0.001 and 0.0025. Velocity uncertainty is bounded by 0.001 before rounding. Sequence wrap and zero gaps are rejected. The two recoded modes pack an extra index into the angle field. Only those modes change its meaning.

| Mode | First grid time | Period | Prediction horizon | Half-bin | Where the index travels |
|---|---:|---:|---:|---:|---|
| time8 | 6.30 | 5.85 | 6.24 | 0.00149 | One of eight generation times |
| lead2 | 6.30 | 5.85 | 6.24 | 0.00149 | Same, decision 2 ms earlier |
| bits3 | 6.45 | 6.10 | 6.16 | 0.00153 | Three bits inside the angle field |
| bits4 | 6.45 | 6.40 | 6.46 | 0.00071 | Four bits inside the angle field |
| fixed3 | 6.25 | Second at 10 | No prediction | — | Two ordinary truthful samples |

The initial report and two ordinary samples in fixed3 give three reports total. Its smooth transitions last 0.6 seconds. For time8 the first bridge starts 0.362 seconds after the snapshot and the second begins at age 1.9 seconds. Both last 0.4 seconds. The source needs eight reserved dates per ordinary time8 transmission, or 1+8(N-1) dates including initialization for N transmitted frames. The extra modes lead2 and bits4 are sensitivity tests.

### Endpoint tests and selection

[Endpoint calculations](../experiments/certificates/endpoints.py) use the same three pairs of histories as the original actuator check. The new tail caps are strict at 5.35, 5.30 and 5.27 seconds. Two independent alternating-series enclosures check the decimal inequalities. The first two gaps and disjoint pairs of later gaps give a strict necessary upper bound of 5.25 N + 1.55 seconds for N at least three. The CSV therefore uses floor plus one on inversion, including when the quotient is an integer. A two-frame truthful fixed policy must end before 12.07 s.

For time8 the predictor still evaluates at age 6.24 s. Only the final hold can continue to age 6.25 s. The updated selector covers 12.55 + 5.85 (N − 2) seconds, counting initialization. This is a guarantee and does not establish the largest feasible endpoint. The legacy data in results/joint.json and the original certificate log are retained for regression. The main CSV and E6 plot use the sharper bounds. The original v1.0.0 comparison is available at its tag.

[Final-hold checks](../experiments/tracking/final_hold.py) compare 12.55 s and 18.40 s with missions shorter by 0.01 s. There are four profiles at each horizon. Check generation times, arrival times, raw bytes and indices in addition to the reported frame count. The revised selector uses two and three frames. The previous rule would choose three and four at the same endpoints. See diagnostics/final_hold.csv. These paired checks are separate from the 314 replay records.

### Three kinds of evidence

1. The interval calculations cover three indistinguishable-report constructions, all 137 regular grid gaps through 6.85 seconds and the shorter 136 candidate generation slots through 6.80 seconds. A separate two-world simulation compares the raw transcripts for all 65 grid points from 3.60 through 6.80 seconds. These pairs are separate from the following extended suite.
2. The 314 extended trials include 64 ambiguity trials (32 pairs), 64 corner initializations, 16 common-prefix tests, 155 horizon/profile/controller combinations and 15 mesh trials. They total 1,102 frames. Ambiguity trials test matching bytes. Corner and mesh tests include perturbed initial states. The remaining common-prefix and profile tests use the nominal equilibrium. The wire audit re-derives forecasts from past input steps and decodes the raw bytes independently. See [the trial index](../reference/tables/E6_trials.csv).
3. [The ablations](../experiments/tracking/ablation.py) use five receiver variants under each of three artificial inputs, plus two cases with a [derived UCI waveform](../evidence/README.md) and five negative codec tests. Under sign reversal the full controller's sampled peak is about 0.0189993. Omitting the forecast bridge gives 0.0301367. For the much milder public waveform the unchanged receiver gives 0.0051123 and holding the initial position gives 0.0036776. A controller can do better on an individual trace and fail the universal requirement. One failed controller never proves a lower bound on all policies.

The 314 replay records store packets as generation tick, arrival tick, hexadecimal bytes, source angle, source velocity and signed noise multiplier. Choices record snapshot tick, forecast, index and generation tick. Fresh runs also include the timing field omitted from reference choices. The seven peak entries measure absolute receiving-reference error, receiving-source error, source-reference error, largest angle, drive, unclipped command and raw slew.

![Guaranteed joint bounds for selected horizons](E6_bounds.svg)

### Receiver and peak definitions

The analytic receiver follows the decoded bridge target y from the prescribed equilibrium. The replay also uses the local gain on the rounded second-joint angle, sampled every 50 ms. It adds −(16 + 4ν₂)(q₂ − y) − (6 + 0.4ν₂)(v₂ − ẏ) to the feedforward command. Both terms vanish on the exact nominal trajectory. On each constant-gain interval, uniqueness preserves that trajectory through the next sample. This reasoning does not extend the guarantee to perturbed starts.

Of the 314 records, 64 form ambiguity pairs and 79 test perturbed starts. The 171 other equilibrium records include 51 time8, 35 bits3 and 15 fixed3 trials. The other 70 are split equally between lead2 and bits4. The 65 transcript pairs and the 17 ablations are separate calculations.

The published sample_peak is the larger of the two tracking errors across all RK4 stage evaluations. Each of the 17 ablations is repeated without local feedback, using identical packets. The file diagnostics/peaks.csv includes both stage maxima, the feedback maximum at accepted step endpoints only, and the corresponding ideal-target diagnostics. Restricting the feedback calculation to endpoints changes five of the original values when rounded to seven decimals. No interpolation or sampled maximum is used to certify continuous-time tracking.

### Limits of the comparison

For 12.07 through 12.55 seconds the two constructive upper bounds agree with their respective lower bounds at two causal and three fixed truthful frames. The recoded fixed alternative takes two. At 30 seconds the causal optimum is five and the fixed lower bound is six. At 100 seconds the causal interval is [15,17] and the fixed lower bound is 19. The last column of the bounds CSV subtracts the causal upper bound from the fixed lower bound. It is a guaranteed saving. None of the simulation traces alone certifies optimality.
