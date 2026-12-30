# Running `mappability` on the primate genomes

Written 2026-12-13, against mappability `9bc6133` (3-stage pre-filter, `ghcr.io/tdw-89/unimap:0.3.0`) and
UniMap.jl `c5bdca6`. Both commits and the image are pushed.

Plan: one species per run. All three platforms use the same inputs, the same grid and the same pipeline commit, so
their results can be compared. Set up the inputs once (section 1), run a small pilot on each platform (section 2),
then run the full genomes:

| Where | Species | Why |
|---|---|---|
| Unity | human first, then bonobo, gorilla, orangutan | Unity has the most free capacity; human is the run to check first |
| AWS (Seqera) | chimp | one species, to compare cost and turnaround |
| MacBook (M3, 16 GB) | macaque, only if the pilot says it will finish | it has the fewest pairs to align; see section 5 before you commit to it |

## 0. Size of the job

These figures come from the GFFs in this directory, using the pipeline's selection rule (NCBI
`gene_biotype=protein_coding`), 1.5 kb flanks, and merging regions whose gap is ≤ max F − 2:

| Species | Genome | PC genes | Regions | Region bp | Est. pairs, zebrafish grid |
|---|---|---|---|---|---|
| human (T2T-CHM13v2.0) | 3.12 Gb | 20,089 | 13,501 | 1.31 Gb | ~3.3 billion |
| chimp (mPanTro3 v2.1) | 3.18 Gb | 22,558 | 15,109 | 1.37 Gb | ~3.4 billion |
| bonobo (mPanPan1 v2.1) | 3.24 Gb | 22,913 | 14,856 | 1.38 Gb | ~3.4 billion |
| gorilla (mGorGor1 v2.1) | 3.55 Gb | 22,655 | 15,441 | 1.33 Gb | ~3.3 billion |
| orangutan (mPonAbe1 v2.1) | 3.26 Gb | 22,220 | 15,152 | 1.32 Gb | ~3.3 billion |
| macaque (T2T-MMU8v2.0) | 3.12 Gb | 21,513 | 14,381 | 1.29 Gb | ~3.2 billion |
| *zebrafish (for reference)* | 1.4 Gb | 28,407 | 12,256 | 1.06 Gb | ~2.8 billion |

Pairs ≈ region bp × 25 channels / step 10: 13 fragment lengths at L=60, plus 12 at L=150, since F=50 is
deduplicated. Each primate has ~20% more pairs than zebrafish, and its bowtie2 index is about twice the size
(~3.5–4 GB in RAM). Every genome is under 4 Gb, so bowtie2 builds the small `.bt2` index.

**Grid.** The commands below use the zebrafish grid (`--read_lengths 60,150 --fragment_lengths
50,75,100,125,150,175,200,250,300,350,400,450,500`) as a placeholder. Replace it with the grid you want, and use the
same grid for every species.

**Compute.** No genome-scale run of the pre-filtered pipeline exists yet. The only measured anchor is the
*un-filtered* pipeline: ~1,000 vCPU-hours of bowtie2 for zebrafish, or ~600–800 pairs/s per M-series core. Scaled
up, an un-filtered primate run would take ~1,200–2,000 core-hours. That is an upper bound. The pre-filter should
remove a large share of it:
- Stage A drops exact multi-copy ties without running bowtie2.
- Stage B aligns deduplicated single-end L-mers, which are ~3–6× fewer than the pairs.

Stage C still aligns pairs paired-end whenever either mate has a secondary hit. In Alu- and L1-rich primate introns
that is likely a substantial fraction. My guess is a 2–5× saving, or **~300–800 core-hours per species**. The
pilot in section 2 replaces this guess with a measurement.

## 1. Inputs (once, for all species)

The FASTAs are only in the `*_fasta.tar.zst` archives. The pipeline needs an uncompressed FASTA with a `.fai`
beside it, a GFF3 (`.gz` is fine), and a prebuilt bowtie2 index. Building six 3 Gb indexes is the one heavy step
here. Do it on Unity in a single array job, then copy what the other two platforms need.

Species keys, file stems and where each GFF lives:

```
human|human/T2T|GCF_009914755.1_T2T-CHM13v2.0_genomic
chimp|chimp|GCF_028858775.2_NHGRI_mPanTro3-v2.1_pri_genomic
bonobo|bonobo|GCF_029289425.2_NHGRI_mPanPan1-v2.1_pri_genomic
gorilla|gorilla|GCF_029281585.2_NHGRI_mGorGor1-v2.1_pri_genomic
pongo_abelii|pongo_abelii|GCF_028885655.2_NHGRI_mPonAbe1-v2.1_pri_genomic
macaque|macaque|GCF_049350105.2_T2T-MMU8v2.0_genomic
```

Save that block as `~/mappability_stage/species.txt`. The commands below read it.

### 1a. On the Mac: compress the GFFs and send everything to Unity

```bash
R=~/Documents/reference_data
S=~/mappability_stage
W=/work/pi_<pi>/<user>/mappability          # your Unity /work directory

while IFS='|' read -r sp dir stem; do
    mkdir -p "$S/ref/$sp"
    if [ -f "$R/$dir/$stem.gff.gz" ]; then cp "$R/$dir/$stem.gff.gz" "$S/ref/$sp/"
    else gzip -c "$R/$dir/$stem.gff" > "$S/ref/$sp/$stem.gff.gz"; fi
    cp "$R/$sp/${sp}_fasta.tar.zst" "$S/ref/$sp/"
done < "$S/species.txt"

rsync -av --progress "$S/" unity.rc.umass.edu:"$W/"
```

This sends ~6.5 GB: the archives are ~1 GB each and the gzipped GFFs ~50 MB each. Don't use the `.sorted.gff.gz`
copies. Coordinate sorting can put child features ahead of their gene.

### 1b. On Unity: unpack, index, build bowtie2 indexes (array job)

First pull the image once, from a compute node:

```bash
W=/work/pi_<pi>/$USER/mappability
mkdir -p $W/apptainer/{tmp,cache,nxf}
export APPTAINER_TMPDIR=$W/apptainer/tmp APPTAINER_CACHEDIR=$W/apptainer/cache
srun -p cpu -c 2 --mem=8G -t 1:00:00 \
    apptainer pull $W/apptainer/nxf/ghcr.io-tdw-89-unimap-0.3.0.img docker://ghcr.io/tdw-89/unimap:0.3.0
srun -p cpu -c 2 --mem=8G -t 1:00:00 bash ~/mappability/containers/check_containers.sh --runtime apptainer  # if you cloned the repo
```

The file name matches the one Nextflow gives its cached image. If you point `NXF_APPTAINER_CACHEDIR` at that
directory, the pipeline reuses this copy instead of pulling another.

`$W/build_refs.sbatch`:

```bash
#!/bin/bash
#SBATCH -J bt2-build
#SBATCH -p cpu
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 8:00:00
#SBATCH --array=1-6
#SBATCH -o %x-%A_%a.log
set -euo pipefail
W=/work/pi_<pi>/$USER/mappability
SIF=$W/apptainer/nxf/ghcr.io-tdw-89-unimap-0.3.0.img
IFS='|' read -r sp dir stem < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $W/species.txt)
cd $W/ref/$sp

member=$stem.fna
[ "$sp" = human ] && member=T2T/$stem.fna
command -v zstd >/dev/null || module load zstd
[ -s $stem.fna ] || zstd -dc ${sp}_fasta.tar.zst | tar -xO "$member" > $stem.fna
[ -s $stem.fna.fai ] || apptainer exec $SIF samtools faidx $stem.fna

mkdir -p bowtie2
apptainer exec $SIF bowtie2-build --threads 8 --seed 1 $stem.fna bowtie2/$stem
```

```bash
sbatch $W/build_refs.sbatch
```

The indexes are built with the container's bowtie2-build, the same build the pipeline aligns with. Each takes
roughly 1.5–3 h. Use 8 threads: bowtie2-build gains little beyond that, so 16 would cost fair-share for no
speed-up. If `module load zstd` fails, find the right name with `module spider zstd`.

Afterwards each species has `$stem.fna`, `$stem.fna.fai`, `$stem.gff.gz` and `bowtie2/$stem.{1,2,3,4,rev.1,rev.2}.bt2`
(~4 GB). Delete the archives on Unity once the `.fna` files exist.

### 1c. Copy chimp to S3 and macaque back to the Mac

```bash
# from Unity (or the Mac), into the bucket in the same region as the Seqera compute environment
aws s3 sync $W/ref/chimp s3://<bucket>/mappability/ref/chimp --exclude '*.tar.zst'

# on the Mac
rsync -av --exclude '*.tar.zst' unity.rc.umass.edu:$W/ref/macaque/ ~/mappability_stage/ref/macaque/
```

### 1d. A pilot gene list per species (~1% of genes)

```bash
mkpilot() {  # mkpilot <gff.gz> <out>
    gzip -dc "$1" | awk -F'\t' '$3=="gene" && $9 !~ /Parent=/ && $9 ~ /gene_biotype=protein_coding/ {
        match($9, /ID=[^;]+/); print substr($9, RSTART+3, RLENGTH-3) }' \
      | awk 'BEGIN { srand(42) } rand() < 0.01' > "$2"
}
# run in $W on Unity (or ~/mappability_stage on the Mac), once per species
mkpilot ref/human/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz pilot_human.txt   # ~200 IDs like gene-TP53
```

## 2. Pilot first, on each platform

Before a full run, run the pilot with `--genes pilot_<species>.txt` and a separate `--outdir`. It costs a few
core-hours and gives you three things:

1. A check that the inputs are wired up. `BUILD_LOCI` stops if the GFF and FASTA name sequences differently.
2. Real `peak_rss` and `%cpu` for `ALIGN_BATCH` and `SCORE` on a primate index, shown in
   `<outdir>/pipeline_info/report.html`.
3. The pre-filter split. Each `ALIGN_BATCH` log (`.command.err` in its work dir, or `nextflow log <run> -f
   name,workdir`) prints `Stage A … seconds`, `Stage B … seconds` and `Stage C … pe_pairs, frac_pe, seconds`.

Projection for the full run:

```
full ALIGN core-h ≈ cpus × [ (t_B + t_C) × (full pairs / pilot pairs) + t_A × (number of full ALIGN tasks) ]
```

Stage A scans the whole genome in every task, whatever the batch size: once per F ≤ L channel the task owns, plus
once. So it is a per-task cost and must not be scaled with the pairs. The pilot's pair count is in `simulation/batches.tsv`. The full run's pair and task counts
appear in its log line `planned … owned pairs; N batch(es), M ALIGN_BATCH task(s)`, or roughly from the table in
section 0 with one task per 35 M pairs per read length (~100 tasks).

## 3. Unity

### What the repo's Unity setup does, and what I'd change

`conf/unity.config` runs Slurm + Apptainer on partition `cpu`, with up to 100 queued jobs.
`ALIGN_BATCH` requests 16 cpus / 20 GB / 3 h, and `SCORE` 8 / 24 GB / 2 h. Memory and time double on each retry.
These sizes were set for zebrafish before the pre-filter existed, and no Unity run has happened yet. They will work
for primates; the primate index adds ~2 GB to what was already a generous memory request. For fair-share:

- **There is no launcher script.** The README runs `nextflow run` on the login node. The head job runs for hours
  and belongs in its own small Slurm job (below).
- **Concurrency is above the group limit.** 100 jobs × 16 cores is 1,600 cores, and Unity caps a research group at
  1,000 cores on general-access partitions. Fair-share charges the same core-hours however many jobs run at once;
  high concurrency only takes your lab's headroom at the same moment. `executor.queueSize = 40` (640 cores) is
  plenty.
- **`cpu-preempt` is the cheaper option.** It doesn't count toward the 1,000-core cap and runs on idle nodes, but a
  job there can be preempted after 2 hours. If the pilot shows `ALIGN_BATCH` under ~90 min, run that process only
  on `queue = 'cpu-preempt,cpu'`: Slurm starts it in whichever partition frees up first. A preempted task is
  retried by `errorStrategy`, but with doubled memory and time. That is harmless, just over-requested. I couldn't
  find in Unity's docs whether preempt usage counts against fair-share. Ask hpc@umass.edu if it matters.
- **Retune requests from the pilot or the first species.** Set memory to ~1.5× the largest `peak_rss` and time to
  ~2× the longest `realtime`. Shorter time limits backfill sooner. Whether over-requested memory costs fair-share
  depends on whether memory has a billing weight. Check with `scontrol show partition cpu | grep -i billing`, and
  check your standing with `sshare -U`. If `%cpu` for `ALIGN_BATCH` is well under ~1,200% of its 1,600%,
  the task isn't using 16 cores, and 8 is the better request.

`$W/unity_primates.config`: a starting point to edit after the pilot. In a `withName` block, restate cpus, memory
and time together.

```groovy
executor { queueSize = 40 }

process {
    withName: ALIGN_BATCH {
        cpus   = 16
        memory = { 16.GB * task.attempt }   // primate index ~4 GB + Julia; lower after the pilot
        time   = { 3.h   * task.attempt }   // ~2x the pilot/first-species max realtime
        // queue = 'cpu-preempt,cpu'        // only if ALIGN_BATCH stays well under 2 h
    }
    withName: SCORE {
        cpus   = 8
        memory = { 24.GB * task.attempt }   // ~2 B per fragment slot x ~3.3 B pairs + slab buffers
        time   = { 3.h   * task.attempt }   // ~20% more pairs than zebrafish
    }
}
```

### Head job

`$W/run_mappability.sbatch`:

```bash
#!/bin/bash
#SBATCH -J mappability
#SBATCH -p cpu
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 2-00:00:00
#SBATCH -o %x-%j.log
# sbatch run_mappability.sbatch <species> [pilot]
set -euo pipefail
W=/work/pi_<pi>/$USER/mappability
SP=$1; MODE=${2:-full}
IFS='|' read -r _ _ STEM < <(grep "^$SP|" $W/species.txt)

module load nextflow            # needs >= 24.10 (25.04 wants Java 17-24): module spider nextflow
export NXF_OPTS='-Xms1g -Xmx4g'
export APPTAINER_TMPDIR=$W/apptainer/tmp APPTAINER_CACHEDIR=$W/apptainer/cache
export NXF_APPTAINER_CACHEDIR=$W/apptainer/nxf

EXTRA=(); OUT=$W/results/$SP
if [ "$MODE" = pilot ]; then EXTRA=(--genes $W/pilot_$SP.txt); OUT=$W/results/${SP}_pilot; fi

mkdir -p $W/runs/$SP && cd $W/runs/$SP
nextflow run tdw-89/mappability -r 9bc6133 -profile unity -c $W/unity_primates.config \
    --fasta $W/ref/$SP/$STEM.fna \
    --gff $W/ref/$SP/$STEM.gff.gz \
    --bowtie2_index $W/ref/$SP/bowtie2/$STEM \
    --read_lengths 60,150 \
    --fragment_lengths 50,75,100,125,150,175,200,250,300,350,400,450,500 \
    "${EXTRA[@]}" --outdir $OUT \
    -w <scratch-workspace>/work/$SP -resume
```

```bash
sbatch $W/run_mappability.sbatch human pilot    # then: sbatch $W/run_mappability.sbatch human
```

- **Work dir.** It now holds only ~2–3 GB of `.scan.gz` shards; the FASTQ/BAM volumes in the README are from before
  the streaming change. A scratch workspace from `ws_allocate` is still the right place for it, because it's
  purgeable and off your quota. Use the path `ws_allocate` prints.
- **Restarting.** If the head job hits its time limit, resubmit the same command; `-resume` reuses every finished
  task. Run species one after another. Fair-share cost is the same either way, and serial runs leave room for
  the rest of the lab.
- **Checking efficiency.** `seff <jobid>` on a few `ALIGN_BATCH` jobs shows CPU and memory efficiency without
  waiting for the report.

## 4. AWS via Seqera (chimp)

### What the repo's Seqera setup does, and what I'd change

`-profile seqera` sets resources only (`ALIGN_BATCH` 16 / 28 GB, `SCORE` 8 / 28 GB). It also gives `SCORE` local
scratch so its output tarball goes to S3 as single objects. That design is right: the compute environment (CE)
supplies the executor, queue, Fusion and Wave. Cost points:

- **Fast instance storage is optional now.** The README recommends NVMe instances (`c6id`/`m6id`) with fast
  instance storage, but that advice dates from the ~70 GB of FASTQs `SIMULATE_AND_BATCH` used to write. With
  streaming, a task's local footprint is the cached FASTA plus index (~8 GB) plus a ~5 GB `SCORE` tarball, which a
  100 GB boot disk holds. Non-"d" instances (`c6i`, `c7i`, `m6i`, `m7i`) cost ~15% less per vCPU. Keep NVMe only if
  you already have that CE.
- **Requests fit c-family instances.** 16 vCPU / 28 GB fits a `c*.4xlarge` (32 GiB). That's the cheapest family per
  vCPU, so the 28 GB request costs nothing extra on AWS. After the pilot, 8 vCPU / ≤15 GB would also pack onto
  `c*.2xlarge`, at the same price per vCPU with better Spot availability.
- **Spot reclaims double memory.** A reclaimed task is retried through `errorStrategy`, so its second attempt asks
  for 56 GB and lands on a larger, pricier instance. Set `aws.batch.maxSpotAttempts = 2` in the launch form's
  Nextflow config. AWS Batch then re-runs reclaimed jobs itself, without counting an attempt.
- **Max CPUs** only sets wall time; the total vCPU-hours stay the same. 256–512 is plenty. First check the
  account's "All Standard (A, C, D, H, I, M, R, T, Z) Spot Instance Requests" quota.
- **Clean up the work dir.** Delete it after the run, or put an S3 lifecycle rule on the work prefix (e.g. expire
  after 14 days). Results are ~5 GB per species.

**Expected cost for chimp:** ~300–800 vCPU-h expected, ~2,000 at most. Spot c-family runs about $0.015–0.025 per
vCPU-h, which is **~$5–20** of compute, ~$50 at the upper bound. On-demand would be ~2.5× that. Any Seqera
platform charges come on top. S3 for the inputs is ~$0.25/month.

### Steps

1. **Compute environment** (Seqera → Compute environments → Add → AWS Batch, Batch Forge):
   - region: same as the bucket
   - work dir: `s3://<bucket>/mappability/work`
   - Wave and Fusion v2 on; fast instance storage optional
   - provisioning: Spot, allocation `SPOT_PRICE_CAPACITY_OPTIMIZED`
   - instance types: `c6i, c7i, m6i, m7i` (or `c6id, m6id` with fast instance storage)
   - max CPUs: 256–512
   - EBS boot disk: 100 GB if not using NVMe
   - head job: on-demand

   Don't reuse the old m5 / 64-CPU CE.
2. **Pipeline** (Launchpad → Add pipeline): repository `https://github.com/tdw-89/mappability`, revision
   `9bc6133`, config profiles `seqera`.
3. **Inputs.** `aws s3 cp pilot_chimp.txt s3://<bucket>/mappability/pilot_chimp.txt`. The `.fai` must sit beside
   the FASTA in S3; step 1c put it there.
4. **Launch the pilot.** Parameters (YAML):

   ```yaml
   fasta: s3://<bucket>/mappability/ref/chimp/GCF_028858775.2_NHGRI_mPanTro3-v2.1_pri_genomic.fna
   gff: s3://<bucket>/mappability/ref/chimp/GCF_028858775.2_NHGRI_mPanTro3-v2.1_pri_genomic.gff.gz
   bowtie2_index: s3://<bucket>/mappability/ref/chimp/bowtie2/GCF_028858775.2_NHGRI_mPanTro3-v2.1_pri_genomic
   read_lengths: "60,150"
   fragment_lengths: "50,75,100,125,150,175,200,250,300,350,400,450,500"
   genes: s3://<bucket>/mappability/pilot_chimp.txt
   outdir: s3://<bucket>/mappability/results/chimp_pilot
   ```

   Nextflow config field:

   ```groovy
   aws.batch.maxSpotAttempts = 2
   ```

   In the `SCORE` task's `.command.err`, check the `df -h .` line: scratch should be the NVMe or the 100 GB boot
   disk, not a small root volume.
5. **Full run.** Remove `genes` and set `outdir: …/results/chimp`. Add any resource changes from the pilot to the
   Nextflow config field, restating cpus, memory and time in each `withName` block.

## 5. Locally on the M3 MacBook (macaque): is it practical?

**Overnight, no. Over a few nights, possibly.** The pilot answers it with real numbers in about an hour.

- **Time.** Un-filtered bowtie2 runs at ~600–800 pairs/s per M-series core. The M3's 4 performance + 4 efficiency
  cores give roughly 3–4.5k pairs/s, so macaque's ~3.2 billion pairs would take **~8–12 days** without the
  pre-filter. With the 2–5× saving guessed above, it's **~2–5 days of continuous compute**. Finishing overnight
  (~10 h) would need a ~25× saving. A fanless MacBook Air also throttles under hours of full load, which makes it
  slower again.
- **Memory.** It fits only if tasks run one at a time. A primate bowtie2 index takes ~3.5–4 GB resident, plus
  Julia. The stock `local` profile allows two 4-cpu `ALIGN_BATCH` tasks at once in 12 GB, which risks swapping on
  16 GB with macOS running. `SCORE` holds ~2 bytes per fragment slot (~6–7 GB for macaque) plus slab buffers, so it
  is tight but plausible. Close other apps during `SCORE`.
- **Disk.** ~20 GB: FASTA 3.1 GB, index ~4 GB, shards ~3 GB, results ~5 GB. You have 78 GB free.
- **It can be spread over several nights.** With `-resume`, stop it in the morning with Ctrl-C (finished
  `ALIGN_BATCH` tasks are cached) and restart it the next evening. You lose only the task in progress, about 35 M
  pairs or roughly 30–120 min.
- **bowtie2 version.** Homebrew's bowtie2 is 2.5.5; the container's is 2.5.2. Bowtie2 versions can place reads
  differently, so a Homebrew macaque is not strictly comparable with the container-run species. Options:
  1. Install 2.5.2 with conda (`conda create -n bt2 -c conda-forge -c bioconda bowtie2=2.5.2`, adding
     `CONDA_SUBDIR=osx-64` to run under Rosetta if there's no arm64 build) and put it first on `PATH`.
  2. Accept the difference for macaque. `score.toml` records the bowtie2 version that ran.
  3. Run macaque on Unity too.
- **UniMap version.** `../UniMap.jl` must be at `c5bdca6`, the commit the image pins. It is now; keep it there.

`~/mappability_stage/local_primates.config`:

```groovy
executor { cpus = 8; memory = '13 GB' }

process {
    withName: BUILD_LOCI   { cpus = 2; memory = 4.GB;  time = 1.h  }
    withName: PLAN_BATCHES { cpus = 4; memory = 4.GB;  time = 2.h  }
    withName: ALIGN_BATCH  { cpus = 8; memory = 12.GB; time = 24.h }   // one at a time
    withName: SCORE        { cpus = 6; memory = 12.GB; time = 24.h }
}
```

Run it from a folder outside any iCloud-synced location, on power, with sleep disabled:

```bash
export JAVA_HOME=$(/usr/libexec/java_home -v 24)
cd ~/mappability_stage && mkdir -p runs/macaque && cd runs/macaque
M=~/mappability_stage/ref/macaque/GCF_049350105.2_T2T-MMU8v2.0_genomic

caffeinate -ims nextflow run ~/Documents/GitHub.nosync/mappability -profile local \
    -c ~/mappability_stage/local_primates.config \
    --unimap_project ~/Documents/GitHub.nosync/UniMap.jl \
    --fasta $M.fna --gff $M.gff.gz --bowtie2_index ${M%/*}/bowtie2/${M##*/} \
    --read_lengths 60,150 \
    --fragment_lengths 50,75,100,125,150,175,200,250,300,350,400,450,500 \
    --genes ~/mappability_stage/pilot_macaque.txt --outdir results_pilot \
    -resume
```

Check that the local checkout is at commit `9bc6133`, or run `nextflow run tdw-89/mappability -r 9bc6133`
instead. Then project the full run with the formula in section 2 and divide by ~3–4k pairs/s. If the projection
comes to more than ~3 nights, move macaque to Unity: it costs a few hundred core-hours there. If you do run it
locally, drop `--genes` and use `--outdir results`. Keep the lid open: closing it sleeps the Mac even under
`caffeinate` unless an external display is attached.

## 6. Doc drift noticed in the mappability repo (not changed)

`README.md` (Scale, Seqera and Unity sections), `HANDOFF.md`, `CLAUDE.md` and the header of
`conf/fusion_scratch.config` still describe the pre-streaming pipeline: `SIMULATE_AND_BATCH`, ~65 GB of FASTQ and
~110 GB of BAM, ~70 GB of local scratch on Seqera, NVMe as a requirement, `unimap:0.2.0`. The configs themselves
are current. The docs are worth updating once a primate run gives real numbers for the Scale section.
