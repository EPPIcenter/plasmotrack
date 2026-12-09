# plasmotrack

An MCMC engine that infers who infected whom in a set of observed *Plasmodium* infections, together with the true genetics of each infection, from noisy genotyping data.

## Language

### Data

**Study**:
The input as the model reads it: Loci with their Allele counts and frequencies; Infections with their observation time, whether symptomatic, their Observed genotypes and the parents the study permits them; and the infection-duration distributions for symptomatic and asymptomatic Infections. Read once from the input files, and built as a literal in tests; a State is built from it. The rules applied to the data (starting genotypes, the frequency floor, the null model) are the State's, not the Study's.
_Avoid_: Input, JSON, nodes, data, dataset

**Infection**:
A single observed *Plasmodium* infection in a single host at a single point in time, carrying one or more genetically distinct parasite strains. The unit the model reasons about — a host observed twice is two Infections.
_Avoid_: Case, sample, patient, host, infection event

**Locus**:
A genotyped position in the parasite genome, with a fixed, known set of Alleles it can take.
_Avoid_: Marker, site, SNP

**Allele**:
One of the possible variants at a Locus.
_Avoid_: Variant, genotype

**Genotype**:
The set of Alleles at one Locus, as a value: what an Observed genotype and a Latent genotype each hold. Compared and hashed by its Alleles; the set algebra over a Locus's Alleles lives on it.
_Avoid_: Bitset, alleles bitset, genetics

**Observed genotype**:
The set of Alleles reported by genotyping at one Locus in one Infection. Fixed data, and noisy — it may report Alleles that are not there and miss Alleles that are.
_Avoid_: Observation, readout, called genotype

**Latent genotype**:
The set of Alleles actually present at one Locus in one Infection. Inferred, never observed; the Observed genotype is a noisy view of it.
_Avoid_: True genotype, inferred genotype, hidden genotype

**COI**:
The number of genetically distinct parasite strains in an Infection. Not a parameter of the model — it is a property of a Latent genotype, so it exists only as something derived from one.
_Avoid_: Complexity of infection (spelled out), multiplicity of infection, MOI, strain count

### Transmission

**Ordering**:
A total order over all Infections, representing the sequence in which they were acquired. This is the sampled representation of the transmission network — the model samples the Ordering, not the network directly. The Ordering owns each Infection's Candidate parents: it answers them as a view and tells an Infection when they change, or when one of them changes genotype.
_Avoid_: Network, topology, tree, permutation, sort order

**Candidate parents**:
For one Infection, the Infections that could have infected it: those that both precede it in the Ordering and are permitted by the study's epidemiological constraints. Changes as the Ordering moves.
_Avoid_: Allowed parents, possible parents, eligible parents

**Mutual pair**:
Two Infections each permitted to have infected the other, so either may come first in the Ordering. Some samplers move a mutual pair as one, exchanging their infection times.
_Avoid_: Reciprocal pair, two-way edge, bidirectional pair

**Clone**:
Of an Infection: the other member of a Mutual pair with it, when their Latent genotypes are the same at every Locus. Which of two clones came first changes no genotype, only the Ordering.
_Avoid_: Twin, duplicate, identical infection

**Family**:
A close Mutual pair, or a connected triple of close pairs (an Infection and two of its close partners). A pair is close when its novelty, in the direction where it is smaller, is at most a fixed limit; the novelty of one Infection over another is the number of Loci, observed in both, where its Observed genotype has an Allele the other's lacks. Built from the data only, so fixed for a Run.
_Avoid_: Group (the sampler's word for any set it moves), cluster, clique, household

**Parent set**:
A specific subset of an Infection's Candidate parents, hypothesised to be the ones that infected it together. Bounded in size — an Infection can be seeded by only so many sources at once.
_Avoid_: Parents, sources, ancestors

**Latent parent**:
A per-Infection unobserved source drawn from the background parasite population, standing in for an infector that was never sampled. Every Infection has one available to it, so no Infection is forced to be explained by the observed data alone. Its genetics are drawn from the Source whether or not it infected the Infection, and are summed out of the model exactly rather than sampled: a Parent set that includes it scores the expected likelihood over every genome the Source could give it (see `doc/marginal-latent-parent.md`).
_Avoid_: Unobserved parent, ghost parent, external parent, imported source. **Not** a transmission network edge, and not to be confused with a Parent set drawn from Candidate parents.

**Unobserved source**:
The manuscript's name for the Latent parent as a member of a Parent set: index 0 in the manuscript's transmission matrices, where the Infections are 1 to n. A Parent set includes the unobserved source when it includes the Infection's Latent parent; an Infection's unobserved-source inclusion q is the weight of its Parent sets that do. Use it when speaking of Parent sets and posterior summaries; use Latent parent for the model component.
_Avoid_: Unobserved parent, ghost parent

**Source**:
The background parasite population that Infections with no observed infector are drawn from. The origin of a Latent parent's genetics.
_Avoid_: Reservoir, background, importation, external

**Transmission process**:
The model component giving the probability of an Infection's Latent genotypes given those of a Parent set — how strains are passed on, lost, and mutated. Marginalises over every possible Parent set analytically rather than sampling one.
_Avoid_: Transmission model, transmission likelihood

**Transmission kernel**:
The arithmetic of the Transmission process for one Locus or one Parent set: a pure function of genotypes, Allele frequencies and the count distributions, holding no Infection, Parameter or cache. One Infection's Transmission term sums its results, kept by the Transmission memo.
_Avoid_: Node transmission process, likelihood function, core

**Transmission memo**:
The per-chain memory of Transmission kernel results, keyed by genome and frequency identity, shared by every Infection's Transmission term. Two lifetime rules: a term begins a batch before each evaluation, and results from before the batch may be gone; and with a sampled Transmission leak, a change of leak puts every result aside and starts afresh, and the Proposal's reject brings them back while its accept drops them.
_Avoid_: Cache (every module has caches; this is the one that is shared), node process, marginal

**Parent pool**:
The Allele distribution a Parent set's transmitted strains draw from at one Locus: each parent weighs the same, spread evenly over the Alleles it carries (see `doc/marginal-latent-parent.md`, section 1).
_Avoid_: Mixture, transmitted frequencies

**Transmission leak**:
The share ε of every Parent pool that comes from the Allele frequencies instead of the parents: the pool becomes (1 − ε) times the parents' plus ε times the Allele frequencies, so a child Allele no parent carries is improbable rather than impossible. A model choice of the Run recipe (`--transmission-leak`), at least 0 and below 1; 0, the default, is the model without one. With a Leak prior it is sampled instead: a Run scalar (`transmission_leak`) starting at the leak given, or just inside the prior's range when the range doesn't strictly hold it, and the Run manifest records that start. See section 6 of `doc/marginal-latent-parent.md`.
_Avoid_: Leakage, contamination, epsilon (in prose), background noise

**Leak prior**:
The prior a sampled Transmission leak has, and the model choice of the Run recipe that makes the leak sampled (`--leak-prior`): log-uniform on a range (`loguniform:LO,HI`) or exponential truncated to (0, 0.5) (`exponential:RATE`). Without one the leak is fixed. Compared by meaning: `loguniform` is `loguniform:1e-07,0.1`.
_Avoid_: Leak distribution, leak hyperprior

**Observation process**:
The model component giving the probability of an Observed genotype given a Latent genotype — how genotyping introduces false positive and false negative Alleles.
_Avoid_: Noise model, measurement model

**Error model**:
How the Observation process's two error rates, false positive and false negative, are shared between Infections; a model choice of the Run recipe (`--error-model`). `infection`, the default: each Infection its own rates. `shared`: one pair of rates for every Infection. `hierarchical`: each Infection its own rates, drawn from a Gamma whose mean and shape are sampled Run scalars (`efp_mean`, `efp_shape`, `efn_mean`, `efn_shape`). Not the Observation process itself, which it parameterises.
_Avoid_: Noise model, error structure, rate pooling

**Allele frequency**:
The prevalence of an Allele at a Locus in the Source population. Inferred, per Locus.
_Avoid_: Population frequency, prior frequency

### Inference

**Sampling iteration**:
One pass in which every parameter gets an update opportunity. The unit of MCMC time and the unit output cadence is expressed in.
_Avoid_: Step, sweep, generation, cycle

**Hot chain**:
The replica running at the target posterior — the only chain whose draws are posterior samples, and the only one written to output.
_Avoid_: Cold chain, main chain, target chain

**Temperature slot**:
A position in the replica-exchange temperature ladder, numbered from 0 (the Hot chain) upward. Replicas move between slots when swaps are accepted; ensemble output and swap counts are indexed by slot, not by replica.
_Avoid_: Rung, level, chain index

**Tempered chain**:
A replica running at a flattened version of the posterior, existing only to help the Hot chain move between modes. Its draws are not posterior samples.
_Avoid_: Heated chain, auxiliary chain

**Run**:
One independent execution of the sampler from its own starting state. Convergence diagnostics that compare replicates — R-hat, ESS — compare Runs, never chains within a Run.
_Avoid_: Chain (in the multi-replicate sense), job, experiment, replicate

**Spread**:
How far an Analysis's Runs disagree on a quantity: the largest of its per-Run means minus the smallest. An Infection's spread is the largest spread over its possible parents, the Latent parent included.
_Avoid_: Chain spread, range, divergence

**Disputed Infection**:
An Infection whose spread exceeds the threshold a convergence check sets: the Runs disagree on who infected it.
_Avoid_: Stuck infection, unconverged node

**Direction flip**:
A disagreement in which one Run has Infection A infecting B and another has B infecting A. The commonest way the transmission network fails to mix.
_Avoid_: Reversal, swap, order flip

**Analysis**:
The Runs of one input, taken together: what posterior summaries pool over and what convergence checks compare.
_Avoid_: Cohort (for one input), experiment, fit

**Draw**:
One sampling-Phase Sampling iteration of one Run that was written to output: one posterior sample. A pooled summary weighs each Run by its Draws.
_Avoid_: Sample, iteration (when a written posterior sample is meant), step

**Edge marginal**:
The posterior probability that one Infection infected another: the mean over Draws of the total weight of the recipient's Parent sets that contain the infector. Only Infection-to-Infection, never the Latent parent.
_Avoid_: Edge probability, edge weight, edge score (except when scoring against truth)

**Latent parent probability**:
The posterior probability that an Infection's Parent set includes its Latent parent.
_Avoid_: q, unobserved-source inclusion, importation probability

**Composition class**:
The kind of a Parent set, by how many observed parents it has and whether it includes the Latent parent: Latent parent only, one observed parent, one observed parent plus the Latent parent, and so on.
_Avoid_: Set type, parent class

**MAP Parent set**:
An Infection's most probable Parent set under the posterior pooled over Draws. The MAP Parent sets of every Infection make the MAP graph.
_Avoid_: Modal set, best set, consensus parents

**Credible collection**:
The fewest of an Infection's most probable Parent sets whose posterior probability together reaches a level, 80% unless stated.
_Avoid_: Credible set (one Parent set is a set), HPD set

**Functional**:
A single number computed from the whole network at each Draw, such as the mean out-degree, so it has a posterior distribution of its own. Reported as a posterior mean with an interval.
_Avoid_: Statistic, metric, summary (when a functional is meant)

**Phase**:
Which part of a Run a Sampling iteration belongs to: burn-in or sampling. Only sampling-Phase draws are posterior samples. A property of every iteration, so every output row carries it — never a switch deciding whether a Run produces output at all.
_Avoid_: Warmup, adaptation period, stage, tuning period

**Run driver**:
The one place that advances a Run from where it stands to its end or to a stop: it moves the Run from burn-in to sampling, and decides when a Checkpoint is taken and when a stop request takes effect. One per Run.
_Avoid_: Runner, engine, main loop, sampler (already the MCMC moves)

**Run recipe**:
Everything that decides how a Run samples and what it records: chain count, temperature ladder, burn-in and sampling lengths, thinning, Window size, Parent-set floor, seed and model choice. Fixed when a Run starts; resuming a Run must keep it, except that sampling may be lengthened. Recorded in the Run manifest.
_Avoid_: Config, settings, options (those are what was given on the command line, before it resolves to a recipe)

**Model choice**:
One of the Run recipe's choices that decide which model a chain samples: the null model, the Transmission leak, the Leak prior and the Error model. Fixed for a Run and never sampled themselves; `ModelChoice` carries them to the State, which builds the Quantities they call for.
_Avoid_: Model options, model config, variant

**Run assembly**:
The one place that turns a resolved Run recipe, the loaded inputs and the checkpoint if there is one into a Run ready to drive: the engine, the Ensemble, the Run recorder and the Run driver, with where the Run starts. It owns the seed draw, the burn-in reset and reseed of a Run started from a checkpoint, and the Run manifest's identity. main and the tests assemble a Run the same way.
_Avoid_: Setup, bootstrap, factory, wiring, main

**Sampler set**:
The samplers attached to one chain, in the fixed order they update in, each with its update frequency and adaptation window. Built once per chain from the State and the Model, and the one place that decides which samplers a Run uses. Every chain in a Run has the same Sampler set, so sampler ids are the same across chains and across Runs from the same input.
_Avoid_: Scheduler, schedule, move set, sampler list

**Term**:
One addend of the Model's log prior or log likelihood: a prior density of one Parameter, an Infection's Observation process at one Locus, or an Infection's Transmission process. A term declares the inputs it depends on once (see Dependency); it evaluates when read, keeps its last value, and saves, accepts and restores that value with its inputs. The Model's running sums take a term's last value out when it goes dirty and add the new one back when it is read.
_Avoid_: Partial likelihood (the class name), component, factor

**Dependency**:
What a term or a cached computation declares about an input: it is marked dirty when the input changes, after any bookkeeping of its own, and it follows the input's saved states, so that a rejected change brings it back to the value it had and an accepted one settles it. An accept marks nothing clean; what nothing read stays dirty and evaluates when next read.
_Avoid_: Listener, subscription, observer, checkpoint target

**Proposal**:
One Metropolis-Hastings step of a sampler, from the first parameter it changes to its accept or reject. The parameters it touches, the target's value before and after, and whether it was accepted live here; a sampler decides what to change and the Hastings adjustment, nothing else. A multiple-try move evaluates tries as Proposals that are reverted rather than counted.
_Avoid_: Move, step (the Sampler set's step is a Sampling iteration), transaction, update

**Pilot**:
The deterministic climb a guided swap (GuidedPairSampler) makes before its random walk: from where the swap leaves the pair, it sets the pair's genotypes one option at a time, best gain first, until none gains. A relocation (see Family move) has its own: it tries each choice of parent inside the Family for each member and keeps the best one's genotypes. Because it draws nothing, the reverse Proposal repeats it rather than correcting for it.
_Avoid_: Warm start, greedy step, preconditioner

**Family move**:
A Proposal over a Family as one: a relocation (GuidedGroupSampler), which gives some members new infection times and redraws the Family's Latent genotypes after a Pilot, or a pair-locus Gibbs Proposal (PairLocusGibbsSampler), which redraws a close pair's Latent genotypes at one Locus together. Made in every Sampler set but the null model's, which has no transmission.
_Avoid_: Group move, family step, cluster update

**Dirichlet independence move**:
An Allele frequency Proposal drawn independently of the current frequencies, from a Dirichlet fitted to the sampler's own past draws over its fitting spans and fixed once burn-in ends. Made by the allele-frequency sampler beside its SALT steps.
_Avoid_: Global move, refresh, Gibbs step

**Quantity**:
One sampled part of the State, named once. The name is the target in its sampler's id, its Trace column or table, and its Checkpoint key. Five kinds: a Run scalar, a per-Infection value, a Locus's Allele frequencies, an Infection's Latent genotype at a Locus, and the Ordering. The priors' hyperparameters and the input are not Quantities, except those an Error model or Leak prior samples: under the hierarchical Error model the rates' means and shapes are Run scalars, and with a Leak prior so is the Transmission leak.
_Avoid_: parameter (the class a Quantity's value lives in), field, variable
### Output

**Trace**:
An output stream recording a quantity's value at individual Sampling iterations, one row each. The only form that preserves how a quantity co-varies with the rest of the state, and so the only form from which a non-linear functional of that quantity can be computed.
_Avoid_: Log, chain, samples, draws (as a stream name)

**Block**:
An output stream recording a quantity accumulated over a contiguous range of Sampling iterations — its Window — rather than at any one of them, one row per Window. The Run-level quantity is the sum over Blocks, and drift between Blocks is the convergence signal.
_Avoid_: Bin, chunk, batch, interval, summary

**Window**:
The contiguous range of Sampling iterations a Block covers. Also the unit of loss when a Run is killed, since a Block reaches disk only when its Window closes.
_Avoid_: Block (for the range itself), period, epoch

**Run event**:
A record of something that happened during a Run that is not a quantity's value at a Sampling iteration.
_Avoid_: Log, internal log, debug log, message

**Run manifest**:
The identity and recipe of a Run — seeds, CLI, versions, input identity — stored with that Run's output. Identity, not a copy of the input data.
_Avoid_: Metadata, config dump, sidecar

**Store**:
The single directory a Run writes its output to: Parquet tables committed per Window, lookup tables describing the Run's layout, the Run manifest, byte-for-byte copies of the Run's input and IDP files, and the checkpoints. A reader trusts only Windows that have a Window marker.
_Avoid_: Output folder, results, database

**Window marker**:
The small file written last when a Window commits, recording its number, Sampling-iteration range and Phase. A Window exists for readers only if its marker does.
_Avoid_: Commit file, done file, sentinel

**Checkpoint**:
The full state needed to continue sampling — every chain's state, RNG state, adaptation state and the Run's position — written after each Window commits. Used to resume the same Run or to start a new Run from a saved state. Not part of the output streams, and not readable as a Trace.
_Avoid_: Snapshot, hotload, save file, restart file

**Run recorder**:
The one place that decides what of a Run reaches its output and when — which Sampling iterations are written, from the Hot chain, with which Phase. One per Run, never one per chain.
_Avoid_: Logger, writer, output manager
