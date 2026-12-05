#!/usr/bin/env bash
# Main pipeline to extract plant barcode sequences from insect Illumina data.
set -euo pipefail

LOG="run_pipeline_$(date +%Y%m%d_%H%M).log"
START_TIME=$(date +%s)

exec > >(awk -v start="$START_TIME" '
{
    now = systime()
    elapsed = now - start
    timestamp = strftime("%Y-%m-%d %H:%M:%S", now)
    printf "[%s] [+%ds] %s\n", timestamp, elapsed, $0
    fflush()
}
' | tee -a "$LOG") 2>&1

trap 'echo "[FATAL] Error on line $LINENO]"; exit 1' ERR

module load ncbi-blast/2.17.0+

PLANT_BARCODE_DIR=${1:-"plant_barcodes"}
DATASET_ARG=${2:-"plant_genes_Nov25"}
DATASET_ARG=${DATASET_ARG%/}
MARKERS=()

for marker in "${3:-}" "${4:-}" "${5:-}"; do
    if [[ -n "$marker" ]]; then
        MARKERS+=("$marker")
    fi
done

# Default markers if none are specified
if [[ ${#MARKERS[@]} -eq 0 ]]; then
    MARKERS=("matK" "rbcL")
fi

THREADS=${THREADS:-32}
EVALUE=${EVALUE:-1e-3}
FASTQ_SUFFIX=${FASTQ_SUFFIX:-"_R1_R2.fastq.gz"}
FASTQ_BATCH_SIZE=${FASTQ_BATCH_SIZE:-10}
GENOME_BATCH_SIZE=${GENOME_BATCH_SIZE:-10}
SLURM_WAIT_POLL=${SLURM_WAIT_POLL:-30}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts"

abs_path() {
    local target=$1
    if [[ "$target" = /* ]]; then
        printf "%s\n" "$target"
    else
        printf "%s/%s\n" "$(pwd)" "${target#./}"
    fi
}

declare -a SBATCH_EXTRA_ARGS=()
if [[ -n "${SLURM_PARTITION:-}" ]]; then
    SBATCH_EXTRA_ARGS+=("--partition" "$SLURM_PARTITION")
fi
if [[ -n "${SLURM_TIME:-}" ]]; then
    SBATCH_EXTRA_ARGS+=("--time" "$SLURM_TIME")
fi
if [[ -n "${SLURM_MEM_PER_CPU:-}" ]]; then
    SBATCH_EXTRA_ARGS+=("--mem-per-cpu" "$SLURM_MEM_PER_CPU")
fi
if [[ -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
    SBATCH_EXTRA_ARGS+=("--cpus-per-task" "$SLURM_CPUS_PER_TASK")
fi
if [[ -n "${SLURM_QOS:-}" ]]; then
    SBATCH_EXTRA_ARGS+=("--qos" "$SLURM_QOS")
fi
if [[ -n "${SLURM_SBATCH_OPTS:-}" ]]; then
    # shellcheck disable=SC2206
    extra_opts=($SLURM_SBATCH_OPTS)
    SBATCH_EXTRA_ARGS+=("${extra_opts[@]}")
fi

if [[ -d "$DATASET_ARG" && -d "$DATASET_ARG/data" ]]; then
    DATASET_ROOT="$DATASET_ARG"
    INSECT_FASTQ_DIR="$DATASET_ARG/data"
elif [[ -d "$DATASET_ARG" ]]; then
    INSECT_FASTQ_DIR="$DATASET_ARG"
    if [[ "$DATASET_ARG" == */data ]]; then
        DATASET_ROOT="${DATASET_ARG%/data}"
    else
        DATASET_ROOT="$DATASET_ARG"
    fi
else
    echo "Insect dataset directory not found: $DATASET_ARG"
    exit 1
fi

if [[ -n "${6:-}" ]]; then
    if [[ "$6" = /* ]]; then
        OUTPUT_DIR="$6"
    else
        OUTPUT_DIR="$DATASET_ROOT/$6"
    fi
else
    OUTPUT_DIR="$DATASET_ROOT/results"
fi
OUTPUT_DIR=$(abs_path "$OUTPUT_DIR")

required_bins=(python3 blastn makeblastdb sbatch squeue)
for bin in "${required_bins[@]}"; do
    if ! command -v "$bin" >/dev/null 2>&1; then
        echo "Missing dependency: $bin"
        exit 1
    fi
done

if [[ ! -d "$PLANT_BARCODE_DIR" ]]; then
    echo "Plant barcode directory not found: $PLANT_BARCODE_DIR"
    exit 1
fi

if [[ ! -d "$INSECT_FASTQ_DIR" ]]; then
    echo "Insect FASTQ directory not found: $INSECT_FASTQ_DIR"
    exit 1
fi

echo "==> Dataset root: $DATASET_ROOT"
echo "==> FASTQ source: $INSECT_FASTQ_DIR"
echo "==> Number of markers: ${#MARKERS[@]}"
echo "==> Selected markers: ${MARKERS[*]}"
if [[ $(printf '%s\n' "${MARKERS[@]}" | sort -u | wc -l) -ne ${#MARKERS[@]} ]]; then
    echo "ERROR: Duplicate markers specified." >&2
    exit 1
fi

FASTAS_DIR="$OUTPUT_DIR/fastas"
BLASTDB_DIR="$OUTPUT_DIR/blastdbs"
BLAST_DIR="$OUTPUT_DIR/blast"
UNIQUE_DIR="$OUTPUT_DIR/unique"
MANIFEST_DIR="$OUTPUT_DIR/manifests"

mkdir -p \
    "$FASTAS_DIR" \
    "$BLASTDB_DIR" \
    "$UNIQUE_DIR" \
    "$MANIFEST_DIR"

for gene in "${MARKERS[@]}"; do
    mkdir -p "$BLAST_DIR/$gene"
done

FASTQ_MANIFEST="$MANIFEST_DIR/fastq_inputs.tsv"
: >"$FASTQ_MANIFEST"

shopt -s nullglob
FASTQ_FILES=("$INSECT_FASTQ_DIR"/*"$FASTQ_SUFFIX")
shopt -u nullglob
if [[ ${#FASTQ_FILES[@]} -eq 0 ]]; then
    echo "No FASTQ files ending with '$FASTQ_SUFFIX' found in $INSECT_FASTQ_DIR"
    exit 1
fi

for fastq in "${FASTQ_FILES[@]}"; do
    sample=$(basename "$fastq")
    sample=${sample%"$FASTQ_SUFFIX"}
    fasta_path="$FASTAS_DIR/${sample}.fasta"
    printf "%s\t%s\t%s\n" "$sample" "$(abs_path "$fastq")" "$fasta_path" >>"$FASTQ_MANIFEST"
done
FASTQ_MANIFEST=$(abs_path "$FASTQ_MANIFEST")
TOTAL_FASTQ=${#FASTQ_FILES[@]}
echo "==> Prepared FASTQ manifest for $TOTAL_FASTQ libraries"

combine_barcodes() {
    local gene=$1
    local pattern=$2
    local target="$OUTPUT_DIR/${gene}_barcodes.fasta"

    shopt -s nullglob
    local files=("$PLANT_BARCODE_DIR"/$pattern)
    shopt -u nullglob

    if [[ ${#files[@]} -eq 0 ]]; then
        echo "No barcode files matching '$pattern' in $PLANT_BARCODE_DIR"
        exit 1
    fi

    cat "${files[@]}" >"$target"
    echo "==> Combined ${gene} barcodes -> $target"
}

for gene in "${MARKERS[@]}"; do
    combine_barcodes "$gene" "${gene}*.fasta"
done

wait_for_job() {
    local job_id=$1
    if [[ -z "$job_id" ]]; then
        echo "Missing Slurm job ID to wait on."
        exit 1
    fi

    while true; do
        local remaining
        remaining=$(squeue --noheader -j "$job_id" 2>/dev/null || true)
        if [[ -z "$remaining" ]]; then
            break
        fi
        sleep "$SLURM_WAIT_POLL"
    done

    if command -v sacct >/dev/null 2>&1; then
        local state
        state=$(sacct -j "${job_id}" --format=State --noheader 2>/dev/null | awk 'NR==1 {gsub(/[[:space:]]/, "", $1); print $1}')
        case "$state" in
        ""|PENDING|RUNNING|COMPLETED|COMPLETING|COMPLETED*)
            ;;
        CANCELLED*|FAILED|TIMEOUT|NODE_FAIL|PREEMPTED)
            echo "[warn] Slurm job ${job_id} finished with state ${state}"
            ;;
        *)
            ;;
        esac
    fi
}

submit_fastq_conversion() {
    local manifest=$1
    local total_tasks=$2
    if (( total_tasks == 0 )); then
        echo "No FASTQ entries to convert."
        return
    fi

    local array_spec="0-$((total_tasks - 1))"
    local concurrency_note="$FASTQ_BATCH_SIZE"
    if (( FASTQ_BATCH_SIZE > 0 )); then
        array_spec="${array_spec}%${FASTQ_BATCH_SIZE}"
    else
        concurrency_note="unlimited"
    fi

    local log_dir
    log_dir=$(abs_path "$FASTAS_DIR/slurm_fastq")
    mkdir -p "$log_dir"

    local sbatch_cmd=(sbatch --parsable --export=ALL --array="$array_spec" --job-name "fastq2fa" --output "$log_dir/slurm-%A_%a.out")
    if [[ ${#SBATCH_EXTRA_ARGS[@]} -gt 0 ]]; then
        sbatch_cmd+=("${SBATCH_EXTRA_ARGS[@]}")
    fi
    sbatch_cmd+=("$SCRIPT_DIR/slurm_fastq_to_fasta.sh" "$manifest" "$SCRIPT_DIR/prepare_fastas.py")

    echo "==> Launching Slurm array for FASTQ -> FASTA (${total_tasks} libraries; max ${concurrency_note} concurrent)"
    local job_id
    job_id=$("${sbatch_cmd[@]}") || {
        echo "Failed to submit Slurm job for FASTQ conversion"
        exit 1
    }
    echo "==> Slurm job ${job_id} submitted for FASTQ conversion"
    wait_for_job "$job_id"
    echo "==> FASTQ conversion job ${job_id} completed"
}

wait_for_blast_files() {
    local gene=$1
    local expected
    expected=$(wc -l <"$MANIFEST_FILE")

    local blast_dir="$BLAST_DIR/$gene"

    echo "==> Waiting for ${expected} BLAST TSV files for ${gene}"
    
    shopt -s nullglob

    while true; do
        local files=("$blast_dir"/*.tsv)
        local count=${#files[@]}
        (( count >= expected )) && break
        sleep 30
    done

    shopt -u nullglob
}

submit_blast_array() {
    local gene=$1
    local skip_db=$2
    local query_abs
    query_abs=$(abs_path "$OUTPUT_DIR/${gene}_barcodes.fasta")
    local outdir_abs
    outdir_abs=$(abs_path "$BLAST_DIR/$gene")
    local blastdb_abs
    blastdb_abs=$(abs_path "$BLASTDB_DIR")
    mkdir -p "$outdir_abs"

    local total_tasks
    total_tasks=$(wc -l <"$MANIFEST_FILE" | tr -d ' ')
    if (( total_tasks == 0 )); then
        echo "No entries found in manifest $MANIFEST_FILE"
        exit 1
    fi

    local array_spec="0-$((total_tasks - 1))"
    local concurrency_note="$GENOME_BATCH_SIZE"
    if (( GENOME_BATCH_SIZE > 0 )); then
        array_spec="${array_spec}%${GENOME_BATCH_SIZE}"
    else
        concurrency_note="unlimited"
    fi

    local sbatch_cmd=(sbatch --parsable --export=ALL --array="$array_spec" --job-name "blast_${gene}" --output "$outdir_abs/slurm-%A_%a.out")
    if [[ ${#SBATCH_EXTRA_ARGS[@]} -gt 0 ]]; then
        sbatch_cmd+=("${SBATCH_EXTRA_ARGS[@]}")
    fi
    sbatch_cmd+=("$SCRIPT_DIR/slurm_blast_task.sh" "$MANIFEST_FILE" "$gene" "$query_abs" "$outdir_abs" "$blastdb_abs" "$skip_db")

    echo "==> Launching Slurm array for ${gene} (${total_tasks} samples; max ${concurrency_note} concurrent)"
    local job_id
    job_id=$("${sbatch_cmd[@]}") || {
        echo "Failed to submit Slurm job for ${gene}"
        exit 1
    }
    echo "==> Slurm job ${job_id} submitted for ${gene}"    
    wait_for_job "$job_id"    
    wait_for_blast_files "$gene"
    echo "==> Slurm job ${job_id} completed for ${gene}"

}

derive_per_sample_unique_hits() {
    local gene=$1
    local gene_blast_dir="$BLAST_DIR/$gene"
    local sample_out_dir="$UNIQUE_DIR/by_sample/$gene"

    mkdir -p "$sample_out_dir"

    shopt -s nullglob
    local sample_files=("$gene_blast_dir"/*.tsv)
    shopt -u nullglob

    if [[ ${#sample_files[@]} -eq 0 ]]; then
        echo "No per-sample BLAST TSV files found for ${gene} in $gene_blast_dir"
        exit 1
    fi

    local processed=0
    for tsv in "${sample_files[@]}"; do
        local sample
        sample=$(basename "$tsv")
        sample=${sample%.tsv}
        if [[ ! -s "$tsv" ]]; then
            echo "[skip] ${gene} BLAST output for ${sample} has no hits; skipping."
            continue
        fi
        set +e
        python3 "$SCRIPT_DIR/collect_unique_hits.py" \
            --blast-tsv "$tsv" \
            --unique-fasta "$sample_out_dir/${sample}_${gene}_unique_hits.fasta" \
            --unique-table "$sample_out_dir/${sample}_${gene}_unique_hits.tsv"
        ((processed++))
        set -e
    done
    echo "==> Deduplicated per-sample ${gene} hits (${processed} samples) -> $sample_out_dir"
}

submit_fastq_conversion "$FASTQ_MANIFEST" "$TOTAL_FASTQ"
sleep 30

MANIFEST_FILE="$MANIFEST_DIR/insect_fastas.tsv"
: >"$MANIFEST_FILE"

sleep 5
sync

if [[ ! -s "$FASTQ_MANIFEST" ]]; then
    echo "[FATAL] FASTQ_MANIFEST empty or missing: $FASTQ_MANIFEST"
    exit 1
fi

while IFS=$'\t' read -r sample _ fasta_path; do
    [[ -z "${sample:-}" ]] && continue
    if [[ ! -f "$fasta_path" ]]; then
        echo "Missing FASTA output for $sample at $fasta_path"
        exit 1
    fi
    printf "%s\t%s\n" "$sample" "$fasta_path" >>"$MANIFEST_FILE"
done <"$FASTQ_MANIFEST"
MANIFEST_FILE=$(abs_path "$MANIFEST_FILE")
TOTAL_SAMPLES=$(wc -l <"$MANIFEST_FILE" | tr -d ' ')
if (( TOTAL_SAMPLES == 0 )); then
    echo "No FASTA entries found in $MANIFEST_FILE"
    exit 1
fi
echo "==> Prepared manifest for $TOTAL_SAMPLES FASTA libraries"

SKIP_DB=0
for gene in "${MARKERS[@]}"; do
    submit_blast_array "$gene" "$SKIP_DB"
    SKIP_DB=1
done

echo "==> Checking for failed BLAST searches"
FAILED_FOUND=0

sleep 10
sync

for gene in "${MARKERS[@]}"; do
    cat $BLAST_DIR/$gene/FAILED_BLASTS_*.tab >> "$BLAST_DIR/$gene/FAILED_BLASTS.tab" 2>/dev/null || true
    if [[ -s "$BLAST_DIR/$gene/FAILED_BLASTS.tab" ]]; then
        echo "The following BLAST searches failed:"
        cat "$BLAST_DIR/$gene/FAILED_BLASTS.tab"
    fi
    fail_file="$BLAST_DIR/$gene/FAILED_BLASTS.tab"
    if [[ -s "$fail_file" ]]; then
        if (( FAILED_FOUND == 0 )); then
            echo "The following BLAST searches failed:"
            FAILED_FOUND=1
        fi
        awk -v g="$gene" '{printf "  - Gene: %s | Sample: %s\n", $1, $2}' "$fail_file"
    fi
done

if (( FAILED_FOUND == 0 )); then
    echo "No BLAST failures detected!"
fi

echo "==> Deriving per-sample unique hits"
for gene in "${MARKERS[@]}"; do
    derive_per_sample_unique_hits "$gene"
done

echo "==> Cleaning up intermediate FASTA files and BLAST databases"
rm -rf "$FASTAS_DIR" "$BLASTDB_DIR" "$MANIFEST_DIR"
rm -f $OUTPUT_DIR/*.fasta

echo "Pipeline complete!"
for gene in "${MARKERS[@]}"; do
    echo "- Per-sample ${gene} hits: $UNIQUE_DIR/by_sample/$gene"
done
echo "To identify plant taxa via GenBank nt, run NCBI_search_run.sh"
