#!/bin/bash
#SBATCH -J callable_beds
#SBATCH -o /callable_beds/logs/callable_beds.out
#SBATCH -e /callable_beds/logs/callable_beds.err
#SBATCH -p normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH -t 3-00:00:00

# Stop on errors, undefined variables, and failed pipes
set -euo pipefail

##### Settings #####

MAXJOBS=4
MIN_DEPTH=3
MAX_DEPTH_MULTIPLIER=3

BAMLIST="/path/to/bamlist.txt"
SEX_LIST="/path/to/sex_chromosomes.txt"
COVERAGE_FILE="/path/to/coverage_per_individual.csv"

OUTTSV="/path/to/callable_sizes.tsv"
BEDDIR="/path/to/callable_beds"

##########

mkdir -p "$BEDDIR"

# Output header
echo -e "ID\tmean_coverage\tmax_depth\tcallable_mb" > "$OUTTSV"

# Loop over all BAMs
while read -r bam; do

	# Skip empty lines
    [[ -z "$bam" ]] && continue
    
	# Check BAM exists
    if [[ ! -f "$bam" ]]; then
        echo "ERROR: BAM does not exist: $bam" >&2
        exit 1
    fi

    # Wait if MAXJOBS jobs are already running
    while [ "$(jobs -r | wc -l)" -ge "$MAXJOBS" ]; do
        sleep 5
    done

    (
        # Extract sample ID, removing .clean and any subsequent suffix
        bam_name=$(basename "$bam" .bam)
        sample=${bam_name%%.clean*}

        echo "Processing $sample"
        echo "BAM: $bam"

        # Retrieve individual mean coverage from the CSV
        mean_cov=$(awk -F',' -v id="$sample" '
            NR == 1 {
                for (i=1; i<=NF; i++) {
                    gsub(/"/, "", $i)
                    gsub(/\r/, "", $i)

                    if ($i == "Sample_ID") sample_col=i
                    if ($i == "Final_Coverage_X") cov_col=i
                }

                if (!sample_col) {
                    print "ERROR: Sample_ID column not found in coverage file" > "/dev/stderr"
                    exit 2
                }
                if (!cov_col) {
                    print "ERROR: Final_Coverage_X column not found in coverage file" > "/dev/stderr"
                    exit 2
                }
                next
            }
            {
                for (i=1; i<=NF; i++) {
                    gsub(/"/, "", $i)
                    gsub(/\r/, "", $i)
                }
                if ($sample_col == id) {
                    print $cov_col
                    exit
                }
            }
        ' "$COVERAGE_FILE")

        # Validate individual coverage
        if [[ -z "$mean_cov" ]]; then
            echo "ERROR: Final_Coverage_X not found for $sample" >&2
            exit 1
        fi

        if ! [[ "$mean_cov" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
            echo "ERROR: Invalid coverage for $sample: [$mean_cov]" >&2
            exit 1
        fi

        # Calculate maximum depth: ceil(multiplier x individual mean coverage)
        max_depth=$(awk -v x="$mean_cov" -v mult="$MAX_DEPTH_MULTIPLIER" '
            BEGIN {
                value = mult * x
                printf "%d", int(value) + (value > int(value))
            }
        ')

        # Create an empty BED if the maximum depth is below the minimum
        if (( max_depth < MIN_DEPTH )); then
            echo "WARNING: $sample has max_depth=$max_depth, below MIN_DEPTH=$MIN_DEPTH"
            : > "${BEDDIR}/${sample}.callable.bed"
            echo -e "${sample}\t${mean_cov}\t${max_depth}\t0.000000" >> "$OUTTSV"
            exit 0
        fi

        echo "  mean coverage = $mean_cov"
        echo "  min depth     = $MIN_DEPTH"
        echo "  max depth     = $max_depth"

        # Keep callable regions within the individual depth range, excluding sex chromosomes
        bedtools genomecov -ibam "$bam" -bga \
            | awk -v MIN="$MIN_DEPTH" -v MAX="$max_depth" '$4 >= MIN && $4 <= MAX {print $1"\t"$2"\t"$3}' \
            | sort -k1,1 -k2,2n \
            | bedtools merge -i - \
            | awk 'NR==FNR{gsub(/\r/, "", $1); sex[$1]; next} !($1 in sex)' "$SEX_LIST" - \
            > "${BEDDIR}/${sample}.callable.bed"

        # Calculate callable genome size in Mb
        callable_mb=$(awk '{s+=($3-$2)} END{printf "%.6f", s/1e6}' \
            "${BEDDIR}/${sample}.callable.bed")

        echo "  callable Mb   = $callable_mb"
        echo -e "${sample}\t${mean_cov}\t${max_depth}\t${callable_mb}" >> "$OUTTSV"
        echo "Finished $sample"

    ) &

done < "$BAMLIST"

wait

echo "Callable region calculation complete."
echo "BED files: $BEDDIR"
echo "Summary:   $OUTTSV"
