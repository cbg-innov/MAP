#!/usr/bin/env bash
map_version="1.2.2-dev"
case " $* " in *" --version "*) echo "MAP $map_version"; exit 0 ;; esac
umask 000
clear
START_TIME=$(date +%s)
start_human=$(date "+%Y-%m-%d %H:%M:%S")
echo -e '\n\n\n########## STARTING MAP ANALYSIS ##########'


# REQUIREMENTS:
# 1) FASTQ files from sequencer
# 2) Parameters file

#######################################################################
############################## OUTLINE ################################

########################### FOR FASTQ FILE ############################
################# STEP 1: Set user-specific arguments #################
################# STEP 2: Collect run parameters ######################
############ STEP 3a: Merge PE reads (Illumina only) ##################
####### STEP 3b: Concatenate raw fastq file (if not pair-ends) ########
############# STEP 4: Filter, demultiplex, primer trim ################

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~# TASK 1 #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
####### STEP 5: Produce low sequence variant clusters by sample #######
#~~~~~~~~~~~~~~~~~~~~~~~~~~~# END TASK 1 #~~~~~~~~~~~~~~~~~~~~~~~~~~~~#

################# STEP 6: Run-wide OTU clustering #####################
######### STEP 7: Chimera check (only for long read) ##################
################### STEP 8: Sequence correction #######################
################### STEP 9: Identify run-wide OTUs ####################
#################### STEP 10: Remove contaminants #####################
############ STEP 11: Perform BIN analysis (if applicable) ############
############# STEP 12: Generate output and html report ################
######################### END MARKER FOR LOOP #########################

############################ END OUTLINE ##############################
#######################################################################



#######################################################################
################# STEP 1: Set user-specific arguments #################
#######################################################################                     


fastq_file="${fastq_file:-/MAP/Metabarcoding/PHAUS_1K_RawReads.fastq.gz}" # One or more files; a wildcard works quoted or unquoted, but please assign a similar prefix! (e.g., PHAUS_Illumina_*.fastq.gz)
params_file="${params_file:-/MAP/Metabarcoding/parameters.xlsx}"
reference_lib_dir="${reference_lib_dir:-/MAP/REFS}"
working_dir="${working_dir:-/MAP/Metabarcoding}" 
scripts_dir="${scripts_dir:-/MAP/SCRIPTS}"     
sintax_cutoff=0.6 #0-1
sintax_randseed=0 #Off by default. A positive integer seeds SINTAX's bootstrap so confidences are reproducible; SINTAX then runs on 1 thread.
pe_reads=0 #Off by default. Use --pe_reads to indicate a paired-end sequencing run (e.g., Illumina)
componentreads=0 #Off by default. Use --componentreads to generate files.
overwrite_output=0 #Off by default. Use --overwrite to replace a previous run's output without asking.
cores_to_leave=2 #How many cores to leave free. MAP will use the rest.
mem_to_leave=2 #How much RAM (in GB) to leave free.
ref_seq_corr="${ref_seq_corr:-/MAP/REFS/reference_seqs_327K.fasta}" # File used for sequence correction

#~#~#~#~#~#~#~#~#~#~#
#Advanced parameters
#~#~#~#~#~#~#~#~#~#~#

#### Ia. UMI and primer overlap minimum proportion. 
# This value is used as a multiplier with UMI lengths during demultiplexing. We recommend 0.75 for UMIs greather than or equal to 12 nucleotides, and 1.0 for UMIs with fewer than 12 nucleotides.
umi_overlap_min=0.75
# This value is used as a multiplier with primer lengths. We recommend 0.75.
primer_overlap_min=0.75
#### Ib. Maximum error rate (Cutadapt parameter) for UMIs (default is 0.125, could be lower for shorter UMI sequences [e.g., < 10bp])
error_umi1=0.125
error_umi2=0.125
#### Ic. Maximum error rate (Cutadapt parameter) for primers (default is 0.2)
error_primer1=0.2
error_primer2=0.2
#### Id. Minimum quality score permitted with Chopper. We recommend 10 for long-read sequences with lower overall predicted quality (Oxford Nanopore) for better retention.
# Quality score closer to 20 is likely more useful for sequences associated with higher overall predicted quality (e.g., HiFi PacBio).
minqual=10
# ... or (if illumina PE data) Maximum expected error value permitted.
maxee=1

#### Ie. minimum and maximum lengths of sequence+primers to be removed with Chopper. 
# These are mainly in place to remove primer dimers and other sequencing errors. We keep these loose to account for variable markers with variable polymorphic lengths. 
min_read_and_primer_length=100
max_read_and_primer_length=1000

# Chimera removal (Illumina)
Ill_chimera_check=1 #On by default. --no_Ill_chimera_check to skip UCHIME chimera screen.
Ill_abskew=2 # Only for paired-end (e.g., Illumina) data. Parameter to be used for the VSEARCH's uchime_denovo command (abskew)
Ill_mindiv=0.8 #Only for paired-end (e.g., Illumina) data. Parameter to be used for the VSEARCH's uchime_denovo command (mindiv)

# Chimera removal (long read data)
LR_abskew=10 # Only for long read (e.g., Oxford Nanopore) data. Parameter to be used for the VSEARCH's uchime_denovo command (abskew)
LR_mindiv=0.0005 #Only for long read (e.g., Oxford Nanopore) data. Parameter to be used for the VSEARCH's uchime_denovo command (mindiv)

#### II. Low sequence variant clustering (by sample)
minsize_unoise=2 # Minimum cluster size (within samples) for paired-end reads using VSEARCH cluster_unoise

#### III. Remove Contaminants
min_rep_prop=0.65 #minimum proportion of replicate samples for OTU to be present in in order for OTUs to be retained
high_dens_prop=0.65 #minimum proportion of replicate samples (of the replicates where OTU is actually present) for OTU sequence count within high kernel density area for OTUs to be retained
alpha_default=0.001 #only if alpha_quantile not defined.
alpha_quantile=0.9 #which quantile of the calculated alpha (contaminated reads floor estimate) to use? 
k_multiplier=1 #factor multiplied by alpha to determine contaminant floor. 1 by default, less than 1 will be more permissive, over 1 will be stricter

#### III. BIN identification (optional)
BIN_percent_ID=0.85 # We recommend 0.85 for short-read data. This is the threshold to keep matches to BINs in final database, regardless of 'formal' BIN assignment. Thresholds below the universal threshold will be labeled "NO MATCH" in final data. 
BIN_maxaccepts=32 #parameter to feed VSEARCH's usearch_global command.
BIN_maxhits=3 #parameter to feed VSEARCH's usearch_global command.
BIN_maxrejects=256 #parameter to feed VSEARCH's usearch_global command.

#### IV. Top reference hit (optional)
top_hit=0 # --top_hit adds the closest reference sequence, % identity and overlap for each OTU as the last columns of the results tables
top_hit_id=0.7 # lowest identity (0-1) reported as a top hit

mem_per_job=auto #memory useage per parallel job. 'auto' estimates RAM needs from the largest individual file (i.e., a sample). Enter a number (in GB) to override 'auto' estimate.
mem_per_job_mult=6 # Safety multiplier applied to the largest sample file when estimating.

update_check=1 # check online for a newer MAP release


while [[ $# -gt 0 ]]; do
 case "$1" in 
    --fastq)
        shift
        fastq_file=""
        while [[ $# -gt 0 && "$1" != --* ]]; do
            fastq_file="${fastq_file:+$fastq_file }$1"
            shift
        done
        if [ -z "$fastq_file" ]; then
            echo "ERROR: --fastq needs at least one file." >&2
            exit 1
        fi
        ;;
    --params)
        params_file="$2"
        shift 2
        ;;
    --refs)
        reference_lib_dir="$2" 
        shift 2 
        ;;
    --wd)
        working_dir="$2" 
        shift 2 
        ;; 
    --scripts)
        scripts_dir="$2" 
        shift 2 
        ;;
    --sintax_cutoff)
        sintax_cutoff="$2"
        shift 2
        ;;
    --sintax_randseed)
        sintax_randseed="$2"
        shift 2
        ;;
    --pe_reads)
        pe_reads=1
        shift
        ;;
    --no_update_check)
        update_check=0
        shift
        ;;           
    --componentreads)
        componentreads=1
        shift
        ;;
    --overwrite)
        overwrite_output=1
        shift
        ;;
    --cores_to_leave)
        cores_to_leave="$2"
        shift 2
        ;;
    --mem_to_leave)
        mem_to_leave="$2"
        shift 2
        ;;
    --mem_per_job)
        mem_per_job="$2"
        shift 2
        ;;
    --mem_per_job_mult)
        mem_per_job_mult="$2"
        shift 2
        ;;
    --ref_seq_corr)
        ref_seq_corr="$2" 
        shift 2 
        ;;
    --umi_overlap_min)
        umi_overlap_min="$2"
        shift 2
        ;;  
    --primer_overlap_min)
        primer_overlap_min="$2"
        shift 2
        ;;      
    --error_umi1)
        error_umi1="$2"
        shift 2
        ;;
    --error_umi2)
        error_umi2="$2"
        shift 2
        ;; 
    --error_primer1)
        error_primer1="$2"
        shift 2
        ;;
    --error_primer2)
        error_primer2="$2"
        shift 2
        ;;
    --maxee)
        maxee="$2"
        shift 2
        ;;
    --minqual)
        minqual="$2"
        shift 2
        ;;
    --min_read_and_primer_length)
        min_read_and_primer_length="$2"
        shift 2
        ;;
    --max_read_and_primer_length)
        max_read_and_primer_length="$2"
        shift 2
        ;;     
    --no_Ill_chimera_check)
        Ill_chimera_check=0
        shift
        ;;
    --Ill_abskew)
        Ill_abskew="$2"
        shift 2
        ;;
    --Ill_mindiv)
        Ill_mindiv="$2"
        shift 2
        ;;      
    --LR_abskew)
        LR_abskew="$2"
        shift 2
        ;;
    --LR_mindiv)
        LR_mindiv="$2"
        shift 2
        ;;
    --minsize_unoise)
        minsize_unoise="$2"
        shift 2
        ;;     
    --min_rep_prop)
        min_rep_prop="$2"
        shift 2
        ;; 
    --high_dens_prop)
        high_dens_prop="$2"
        shift 2
        ;; 
    --alpha_default)
        alpha_default="$2"
        shift 2
        ;; 
    --alpha_quantile)
        alpha_quantile="$2"
        shift 2
        ;;
    --k_multiplier)
        k_multiplier="$2"
        shift 2
        ;;
    --BIN_percent_ID)
        BIN_percent_ID="$2"
        shift 2
        ;;
    --BIN_maxaccepts)
        BIN_maxaccepts="$2"
        shift 2
        ;;
    --BIN_maxhits)
        BIN_maxhits="$2"
        shift 2
        ;;
    --BIN_maxrejects)
        BIN_maxrejects="$2"
        shift 2
        ;;
    --top_hit)
        top_hit=1
        shift
        ;;
    --top_hit_id)
        top_hit_id="$2"
        shift 2
        ;;
    *)
        echo "Unknown option: $1" 
        exit 1 
        ;; 
    esac
done

#### Options used in integer arithmetic or passed to vsearch as integers
if ! [[ "$mem_per_job_mult" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: --mem_per_job_mult must be a positive whole number (got '$mem_per_job_mult')." >&2
    exit 1
fi
if ! [[ "$sintax_randseed" =~ ^[0-9]+$ ]]; then
    echo "ERROR: --sintax_randseed must be a whole number; 0 (default) leaves SINTAX unseeded (got '$sintax_randseed')." >&2
    exit 1
fi

if ! awk -v v="$top_hit_id" 'BEGIN { exit !(v ~ /^(0?\.[0-9]+|1(\.0*)?)$/ && v > 0) }'; then
    echo "ERROR: --top_hit_id must be a number above 0 and up to 1, e.g. 0.7 (got '$top_hit_id')." >&2
    exit 1
fi

for opt in BIN_maxaccepts BIN_maxhits BIN_maxrejects; do
    if ! [[ "${!opt}" =~ ^[0-9]+$ ]]; then
        echo "ERROR: --$opt must be a whole number (got '${!opt}')." >&2
        exit 1
    fi
done

#### MAP version and update check
echo "MAP version: $map_version"
update_msg=""
if [ "$update_check" -eq 1 ]; then
    latest_version=$(curl -fsS --max-time 5 "https://api.github.com/repos/cbg-innov/MAP/tags?per_page=100" 2>/dev/null \
        | grep -o '"name": *"v[0-9][0-9]*\.[0-9][0-9]*\.[0-9][0-9]*"' | grep -o '[0-9][0-9.]*[0-9]' | sort -V | tail -1)
    if [ -n "$latest_version" ] && [ "$latest_version" != "$map_version" ] \
       && [ "$(printf '%s\n%s\n' "$map_version" "$latest_version" | sort -V | tail -1)" = "$latest_version" ]; then
        update_msg="MAP $latest_version is available (this run uses $map_version). To update: docker compose pull (or docker pull ghcr.io/cbg-innov/map:latest); if you pinned MAP_VERSION, set it to $latest_version."
        echo "NOTE: $update_msg"
    fi
fi

#### Resolve relative input paths against the launch directory (BEFORE any cd) (to avoid using the full $HOME path).
make_abs() { case "$1" in /*) printf '%s' "$1" ;; "") printf '' ;; *) printf '%s/%s' "$PWD" "$1" ;; esac; }
fastq_abs=""
for f in $fastq_file; do
    fastq_abs="${fastq_abs:+$fastq_abs }$(make_abs "$f")"
done
fastq_file="$fastq_abs"
for f in $fastq_file; do
    if [ ! -f "$f" ]; then
        echo "ERROR: --fastq input not found: $f" >&2
        exit 1
    fi
done

#### Issue warning if fastq files containing 'R1' and 'R2' are detected, but -pe_reads is not turned on.
if [ "$pe_reads" -eq 0 ]; then
    n_r1=$(printf '%s\n' $fastq_file | grep -cE '_R1[_.]|_1\.fastq')
    n_r2=$(printf '%s\n' $fastq_file | grep -cE '_R2[_.]|_2\.fastq')
    if [ "$n_r1" -gt 0 ] && [ "$n_r2" -gt 0 ]; then
        echo "WARNING: the --fastq files look like paired-end R1/R2 mates, but --pe_reads was not given." >&2
        echo "         They will be analysed as single-end (long-read) data. Add --pe_reads if they are Illumina pairs." >&2
    fi
fi
params_file="$(make_abs "$params_file")"
reference_lib_dir="$(make_abs "$reference_lib_dir")"
working_dir="$(make_abs "$working_dir")"
scripts_dir="$(make_abs "$scripts_dir")"
ref_seq_corr="$(make_abs "$ref_seq_corr")"

echo "Using fastq file(s): $fastq_file"
echo "Using parameters file: $params_file"
echo "Using reference directory: $reference_lib_dir"
echo "Using working directory: $working_dir"
echo "Using scripts directory: $scripts_dir"
echo "Sintax cutoff: $sintax_cutoff"
echo "Using paired-end reads: $([ "$pe_reads" -eq 1 ] && echo on || echo off)"
echo "Saving OTU component reads: $([ "$componentreads" -eq 1 ] && echo on || echo off)"
echo "Illumina chimera screen: $([ "$Ill_chimera_check" -eq 1 ] && echo on || echo off)"
echo "Top reference hit columns: $([ "$top_hit" -eq 1 ] && echo "on (identity >= $top_hit_id)" || echo off)"

#######################################################################
############################# FUNCTIONS ###############################
#######################################################################

#### Function to process one chunk
process_chunk() {
    local chunk="$1"
    local outfile="$2"

    local tmp_out="${outfile}_$(basename "$chunk").tmp"

    echo "  [START] Processing chunk $(basename "$chunk")..."

    # ensure file exists
    : > "$tmp_out"
    
    awk -v min="$minreads" -v out="$tmp_out" '
        BEGIN { keep=0; written=0 }
        /^>/ {
            reads = 0
            pos = index($0, "|reads-")
            if (pos > 0) {
                reads = substr($0, pos + 7) + 0
            }
            keep = (reads >= min)
        }
        { if (keep) { print > out; written++ } }
        END { printf "[DONE] %s: wrote %d sequences\n", FILENAME, written > "/dev/stderr" }
    ' "$chunk"
}
export -f process_chunk

process_fasta() {
    local fasta="$1"
    local filtered="$2"
    echo "Processing $fasta..."
    awk -v min="$minreads" '
        /^>/ {
            reads = 0
            pos = index($0, "|reads-")
            if (pos > 0) reads = substr($0, pos + 7) + 0
            keep = (reads >= min)
        }
        keep { print }
    ' "$fasta" > "$filtered"
}


export -f process_fasta
############################ END FUNCTIONS ##############################
#########################################################################

#########################################################################
########################### PROCESS (task1) #############################

#~#~#~#~#~#~#~#~#~#~#~#~#~#~##~#~#~#
#~#~#~#~#~#~#~#~ TASK 1 ~#~#~#~#~#~#
#~#~#~#~#~~#~#~#~#~#~#~#~#~#~#~#~#~#

task1() (
#######################################################################
####### STEP 5: Produce low sequence variant clusters by sample #######
#######################################################################
    echo "Using $cores cores"
    echo "Using $minreads minreads" 
    local fasta="$1"
    local sampleid="$(basename "$fasta" .fasta)"
    

    #### FOR PAIRED END READS only - Chimera screen using UCHIME
    if [ "$pe_reads" -eq 1 ]; then
        #### Dereplicate. 
        vsearch --derep_fulllength "${sampleid}.fasta" \
            --output "${sampleid}.d.fasta" \
            --sizeout \
            || { echo "ERROR: vsearch failed for sample ${sampleid}" >&2; exit 1; }

        if [ "$Ill_chimera_check" -eq 1 ]; then
            echo -e "******** Performing chimera screen..."
            vsearch --uchime_denovo "${sampleid}.d.fasta" \
                --chimeras "${sampleid}.chimeras.fasta" \
                --nonchimeras "${sampleid}.nonchimeras.fasta" \
                --fasta_width 0 \
                --abskew $Ill_abskew \
                --mindiv $Ill_mindiv \
            || { echo "ERROR: vsearch failed for sample ${sampleid}" >&2; exit 1; }
        else
            echo -e "******** Chimera screen disabled (--no_Ill_chimera_check), skipping..."
            mv "${sampleid}.d.fasta" "${sampleid}".nonchimeras.fasta
        fi
    else
        mv "${sampleid}.fasta" "${sampleid}".nonchimeras.fasta
    fi

    #### Cluster 
    echo -e "******** Making low sequence variant clusters for $sampleid..."
    if [ "$pe_reads" -eq 1 ]; then
        if [ "$componentreads" -eq 0 ]; then
           vsearch --cluster_unoise "${sampleid}.nonchimeras.fasta" \
            --consout "${sampleid}_consensus.fasta" \
            --iddef 3 \
            --sizein \
            --sizeout \
            --minsize $minsize_unoise \
            --threads 1 \
            || { echo "ERROR: vsearch failed for sample ${sampleid}" >&2; exit 1; }
        else
            vsearch --cluster_unoise "${sampleid}.nonchimeras.fasta" \
            --consout "${sampleid}_consensus.fasta" \
            --clusters "${sampleid}|OTU" \
            --iddef 3 \
            --sizein \
            --sizeout \
            --minsize $minsize_unoise \
            --threads 1 \
            || { echo "ERROR: vsearch failed for sample ${sampleid}" >&2; exit 1; }
        fi
    else
        if [ "$componentreads" -eq 0 ]; then
           vsearch --cluster_fast "${sampleid}.nonchimeras.fasta" \
            --id "$(awk -v p="$otu_id1" 'BEGIN { printf "%.6f", p/100 }')" \
            --consout "${sampleid}_consensus.fasta" \
            --iddef 3 \
            --sizeout \
            --threads 1 \
            || { echo "ERROR: vsearch failed for sample ${sampleid}" >&2; exit 1; }
        else
            vsearch --cluster_fast "${sampleid}.nonchimeras.fasta" \
            --id "$(awk -v p="$otu_id1" 'BEGIN { printf "%.6f", p/100 }')" \
            --consout "${sampleid}_consensus.fasta" \
            --clusters "${sampleid}|OTU" \
            --iddef 3 \
            --sizeout \
            --threads 1 \
            || { echo "ERROR: vsearch failed for sample ${sampleid}" >&2; exit 1; }
        fi
    fi


    #### Delete pre-clustered file
    rm "$sampleid".fasta "$sampleid".d.fasta "$sampleid".nonchimeras.fasta

    #### Rename OTU consensus sequence headers to correct OTU name
    consensus_fasta="${sampleid}_consensus.fasta"
    renamed_fasta="${sampleid}_consensus_renamed.fasta"

    awk -v sampleid="$sampleid" '
        BEGIN { otu=0 }
        /^>/ {
            reads=1
            # extract number after ";size=" if present
            if ($0 ~ /;size=[0-9]+/) {
                # split on ";size=" and take the number part
                split($0, parts, ";size=")
                reads=parts[2] + 0   # convert to number
            }
            print ">" sampleid "|OTU" otu "|reads-" reads
            otu++
            next
        }
        { print }
        ' "$consensus_fasta" > "$renamed_fasta"
    mv "$renamed_fasta" "$consensus_fasta"

    #### Filter OTU sequences with fewer than minreads (in both consensus and component read files if necessary)
    echo "******** Filtering OTUs below $minreads reads..."
    consensus_fasta="${sampleid}_consensus.fasta"
    filtered_fasta="${sampleid}_consensus_filtered.fasta"

    #### Export variables for parallel jobs
    export minreads cores

    #### Run filtering
    process_fasta "$consensus_fasta" "$filtered_fasta"

    if [ "$componentreads" -eq 1 ]; then

        export minreads sampleid

        process_otu() {
            local f="$1"

            # skip if file doesn't exist (race conditions)
            [ -e "$f" ] || return

            # count sequences
            local seq_count
            seq_count=$(grep -c "^>" "$f")

            local newname="${f}_ComponentReads.fasta"
            echo "Keeping $f → $newname"
            cp -- "$f" "$runid"_"$marker"_"$ampsize"_OTU_Component_Reads/"$newname"
            rm -f -- "$f"
        }

        export -f process_otu

        echo "Finding OTU component files for sample '$sampleid'..."

        # Stream into GNU Parallel safely (handles unlimited files)
        find . -maxdepth 1 -type f -name "${sampleid}|OTU*" -print0 \
            | parallel -0 --bar -j 1 process_otu {}
    fi

    #### Replace consensus file with filtered one
    mv "${sampleid}_consensus_filtered.fasta" "${sampleid}_consensus.fasta"

    #### Convert final OTU FASTA to single-line
    awk '{if(NR==1) {print $0} else {if($0 ~ /^>/) {print "\n"$0} else {printf $0}}}' "${sampleid}_consensus.fasta" > "${sampleid}_consensus2.fasta"

    rm "${sampleid}_consensus.fasta"

    #### Prepare global cleanup step
    echo -e "Preparing global cleanup step..."
    grep -h ">" "${sampleid}_consensus2.fasta" \
        | sed 's/^>//; s/|reads-.*$//' >> keep.txt

)


############################ END PROCESSES ##############################
#########################################################################


#########################################################################
###################### EXECUTE PIPELINE: START ##########################

#######################################################################
################# STEP 2: Collect run parameters #######################
#######################################################################

#### Detect number of cores
cores=$(($(getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu) - $cores_to_leave))

#### Detect usable memory - This will automatically use Docker settings.
if [ -r /proc/meminfo ]; then
    mem_total_kb=$(awk '/^MemTotal:/{print $2}' /proc/meminfo)
    if [ -r /sys/fs/cgroup/memory.max ]; then
        cg_max=$(cat /sys/fs/cgroup/memory.max)
        [ "$cg_max" != max ] && mem_total_kb=$(( cg_max / 1024 ))
    fi
else
    mem_total_kb=$(( $(sysctl -n hw.memsize 2>/dev/null || echo 0) / 1024 ))
fi
mem_total=$(( mem_total_kb / 1024 / 1024 ))

if [ "$mem_total" -lt 1 ]; then
    echo "NOTE: could not compute memory of machine."
    echo "      MAP parallelization will be controlled by core count alone"
    mem_budget=0
else
    #### Never reserve more than a quarter of what the container actually has.
    mem_leave_cap=$(( mem_total / 4 ))
    [ "$mem_leave_cap" -lt 1 ] && mem_leave_cap=1
    if [ "$mem_to_leave" -gt "$mem_leave_cap" ]; then
        echo "NOTE: --mem_to_leave (${mem_to_leave}GB) exceeds a quarter of the ${mem_total}GB available; using ${mem_leave_cap}GB."
        mem_to_leave=$mem_leave_cap
    fi

    mem_budget=$(( mem_total - mem_to_leave ))
    if [ "$mem_budget" -lt 1 ]; then
        echo "WARNING: --mem_to_leave (${mem_to_leave}GB) is larger than the ${mem_total}GB this machine offers."
        echo "         Falling back to 1GB. Lower --mem_to_leave to use more of it."
        mem_budget=1
    fi
fi


#### Collect and reformat parameters information
mkdir -p "$working_dir" || { echo "ERROR: cannot create working directory '$working_dir'." >&2; exit 1; }
cd "$working_dir" || { echo "ERROR: cannot enter working directory '$working_dir'." >&2; exit 1; }

#### Ask to overwrite previous output directory, if detected.
if [ -d ./output ] && [ -n "$(ls -A ./output 2>/dev/null)" ]; then
    if [ "$overwrite_output" -eq 1 ]; then
        echo "******** --overwrite given: removing previous results in ${working_dir}/output"
        rm -rf ./output
    elif [ -t 0 ]; then
        echo
        echo "A previous run's results already exist in:"
        echo "    ${working_dir}/output"
        echo
        printf "Overwrite them? [y]es / [k]eep both / [N]o (abort): "
        read -r reply
        case "$reply" in
            [Yy]*)
                rm -rf ./output
                echo "******** Previous results removed."
                ;;
            [Kk]*)
                stamp=$(date +%Y%m%d-%H%M%S)
                mv ./output "./output_${stamp}"
                echo "******** Previous results moved to ${working_dir}/output_${stamp}"
                ;;
            *)
                echo "Aborting. Re-run with --overwrite, or point --wd somewhere else." >&2
                exit 1
                ;;
        esac
    else
        echo "ERROR: ${working_dir}/output already holds results from a previous run." >&2
        echo "       Re-run with --overwrite, point --wd somewhere else, or remove it manually." >&2
        echo "       (Not prompting because this run has no terminal attached.)" >&2
        exit 1
    fi
fi

python3.12 <<XL1
import os
import pandas as pd
import re
import sys



PF = "${params_file}"
xls = pd.ExcelFile(PF)

def fmt(x):
    s = str(x)
    if re.fullmatch(r"[0-9.]+", s):
        return f"{round(float(x), 1):.1f}"
    return s

def fmt_pct(x):   # thresholds: no rounding (0.977 must not become 1.0)
    s = str(x)
    if re.fullmatch(r"[0-9.]+", s):
        return f"{float(x):g}"
    return s

def cell(x):
    return "" if (x is None or (isinstance(x, float) and pd.isna(x))) else x

# 'UMIs and Primers': Run Name (top header) + per-sample table 
up_raw = pd.read_excel(PF, sheet_name="UMIs and Primers", header=None)
plate_row = None
for i in range(up_raw.shape[0]):
    if str(cell(up_raw.iloc[i, 0])).strip().lower() == "plate":
        plate_row = i
        break
if plate_row is None:
    sys.exit("ERROR: no 'Plate' header row found in 'UMIs and Primers'.")

run_id = None
for i in range(plate_row):
    vals = [str(cell(v)) for v in up_raw.iloc[i, :].tolist()]
    for j, v in enumerate(vals):
        if v.strip().rstrip(":").strip().lower() == "run name":
            for k in range(j + 1, len(vals)):
                if vals[k].strip() != "":
                    run_id = vals[k].strip()
                    break
            break
    if run_id:
        break
if not run_id:
    sys.exit("ERROR: 'Run Name' not found in the header block atop 'UMIs and Primers'.")

up = pd.read_excel(PF, sheet_name="UMIs and Primers", header=plate_row)
up.columns = [str(c).strip() for c in up.columns]
up = up[up["Sample"].notna() & (up["Sample"].astype(str).str.strip() != "")]

# Each row is one well, and its reads are written to a file named after the sample, so a name
# used on two rows would keep only one well's reads.
sample_names = up["Sample"].astype(str).str.strip()
repeated = sorted(sample_names[sample_names.duplicated()].unique())
if repeated:
    sys.exit("ERROR: sample name(s) used on more than one row of 'UMIs and Primers': "
             + ", ".join(repeated) + "\n"
             "       Each well needs its own name (e.g. add _Rep2 for a replicate, or the plate to a control name).")

# 'Dictionary Update': primer lookup + run-level params 
dic = pd.read_excel(PF, sheet_name="Dictionary Update")
dic.columns = [str(c).strip() for c in dic.columns]

# Older parameters files record paired-end in a 'Paired-End Reads' column; it is now the
# --pe_reads flag. If such a column is present it must agree with the flag.
PE_FLAG = int("${pe_reads}")
if "Paired-End Reads" in dic.columns:
    pe_vals = {str(v).strip().lower() for v in dic["Paired-End Reads"] if str(cell(v)).strip()}
    pe_yes = pe_vals & {"yes", "y", "true", "1"}
    pe_no = pe_vals & {"no", "n", "false", "0"}
    if pe_yes and pe_no:
        sys.exit("ERROR: 'Paired-End Reads' in 'Dictionary Update' mixes Yes and No. "
                 "A run is either paired-end or not; fix the column, or delete it and use --pe_reads.")
    if pe_yes and not PE_FLAG:
        sys.exit("ERROR: this parameters file says 'Paired-End Reads: Yes', but --pe_reads was not given.\n"
                 "       Paired-end is now set with the --pe_reads flag. Add --pe_reads to your command\n"
                 "       (you can then delete the 'Paired-End Reads' column).")
    if pe_no and PE_FLAG:
        sys.exit("ERROR: --pe_reads was given, but this parameters file says 'Paired-End Reads: No'.\n"
                 "       Remove --pe_reads for long-read data, or fix/delete the 'Paired-End Reads' column.")
if dic.shape[0] == 0:
    sys.exit("ERROR: 'Dictionary Update' tab is empty.")

run_cols = ["Min Reads per OTU", "Replicates per Sample",
            "Intra-OTU Clustering Threshold", "Inter-OTU Clustering Threshold"]
miss_run = [c for c in run_cols if c not in dic.columns]
if miss_run:
    sys.exit(f"ERROR: 'Dictionary Update' missing run-level column(s): {miss_run}")

minreads = cell(dic.iloc[0]["Min Reads per OTU"])
numreps  = cell(dic.iloc[0]["Replicates per Sample"])
otu1     = cell(dic.iloc[0]["Intra-OTU Clustering Threshold"])
otu2     = cell(dic.iloc[0]["Inter-OTU Clustering Threshold"])

dict_need = ["Forward Primer Name", "Reverse Primer Name",
             "Forward Primer Sequence", "Reverse Primer Sequence",
             "Marker", "Reference Library",
             "Min Amplicon Length", "Max Amplicon Length", "Target Amplicon Length"]
miss_d = [c for c in dict_need if c not in dic.columns]
if miss_d:
    sys.exit(f"ERROR: 'Dictionary Update' missing column(s): {miss_d}")

lut = {}
for _, d in dic.iterrows():
    lut[(str(d["Forward Primer Name"]).strip(),
         str(d["Reverse Primer Name"]).strip())] = d


RC_COL = "Reverse Complement"
RC_YES = {"yes", "y", "1", "true", "-", "minus", "reverse", "rc"}
rc_pairs = []
if RC_COL in dic.columns:
    for _, d in dic.iterrows():
        if str(cell(d[RC_COL])).strip().lower() in RC_YES:
            rc_pairs.append((str(d["Forward Primer Sequence"]).strip(),
                             str(d["Reverse Primer Sequence"]).strip()))
rc_file = f"rc_primers_{run_id}.txt"
if rc_pairs:
    with open(rc_file, "w") as fh:
        for fwd_seq, rev_seq in rc_pairs:
            fh.write(f"{fwd_seq}\t{rev_seq}\n")
    print(f"Reads will be reverse-complemented for {len(rc_pairs)} '{RC_COL}' row(s) in 'Dictionary Update'.")
elif os.path.exists(rc_file):
    os.remove(rc_file)   # never let a previous run's flags leak into this one

# runinfo.txt : runid, numreps, minreads, otu_id1, otu_id2 (percent identity)
with open("runinfo.txt", "w") as f:
    for v in [run_id, fmt(numreps), fmt(minreads), fmt_pct(otu1), fmt_pct(otu2)]:
        f.write(f"{v}\n")

#  mapping_<run>.txt : expand primer NAMES to sequences + dictionary fields 
MAP_COLS = ["Plate", "Well", "Sample", "Forward Primer", "Reverse Primer",
            "Forward UMI", "Reverse UMI", "Marker",
            "Min Amplicon Length", "Max Amplicon Length", "Target Amplicon Length",
            "Reference Library", "Negative Control"]
rows = []
for _, r in up.iterrows():
    fn = str(cell(r.get("Forward Primer Name", ""))).strip()
    rn = str(cell(r.get("Reverse Primer Name", ""))).strip()
    if (fn, rn) not in lut:
        sys.exit(f"ERROR: primer pair not in 'Dictionary Update': {fn} / {rn}")
    d = lut[(fn, rn)]
    rows.append([
        cell(r.get("Plate", "")), cell(r.get("Well", "")), cell(r.get("Sample", "")),
        d["Forward Primer Sequence"], d["Reverse Primer Sequence"],
        cell(r.get("Forward UMI", "")), cell(r.get("Reverse UMI", "")),
        d["Marker"], d["Min Amplicon Length"], d["Max Amplicon Length"],
        d["Target Amplicon Length"], re.sub(r"\.fasta$", "", str(cell(d["Reference Library"])).strip()),
        cell(r.get("Negative Control", "")),
    ])
out = pd.DataFrame(rows, columns=MAP_COLS)
with open(f"mapping_{run_id}.txt", "w") as fh:
    fh.write("\t".join(MAP_COLS) + "\n")
    out.to_csv(fh, sep="\t", header=False, index=False)

# metadata_<run>.txt : from 'Bulk Sample Metadata' 
meta_sheet = "Bulk Sample Metadata" if "Bulk Sample Metadata" in xls.sheet_names else "Sample Metadata"
metadata = pd.read_excel(PF, sheet_name=meta_sheet)
metadata.to_csv(f"metadata_{run_id}.txt", sep="\t", header=True, index=False)
XL1
if [ $? -ne 0 ]; then
    echo "ERROR: stopping — the parameters file could not be read or was rejected (see the message above)." >&2
    exit 1
fi

#### Remove any Windows carriage returns from mapping file
sed -i.bak 's/\r$//' mapping*.txt && rm -f mapping*.txt.bak

#### Extract info from parameters file
read -r runid < <(sed -n '1p' runinfo.txt)
read -r numreps  < <(sed -n '2p' runinfo.txt)
numreps=${numreps%.*}   # convert to integer
read -r minreads < <(sed -n '3p' runinfo.txt)
minreads=${minreads%.*}   # convert to integer
read -r otu_id1  < <(sed -n '4p' runinfo.txt)
read -r otu_id2  < <(sed -n '5p' runinfo.txt)

#### Clustering thresholds are percent identity (e.g. 95, 97.7). Before the run starts, MAP asks about values that look
#### like another format: up to 1 = a fraction (0.95 identity or 0.05 distance), under 50 = percent distance (MAP 1.2.1).
#### Intra-OTU is long reads only (cluster_fast --id); paired-end reads use cluster_unoise and ignore it.
check_identity() {
    local col=$1 var=$2 val=${!2} name=${1%% Clustering*} conv alt how reply
    if [ "$var" = otu_id1 ] && [ "$pe_reads" -eq 1 ]; then
        [ -n "$val" ] && echo "******** '$col' is for long reads only; ignored for paired-end reads."
        return 0
    fi
    if [ -z "$val" ]; then
        echo "ERROR: '$col' is blank in the parameters file. Enter percent identity (e.g. 97.7)." >&2; exit 1
    fi
    awk -v v="$val" 'BEGIN { exit !(v ~ /^[0-9]+(\.[0-9]+)?$/ && v <= 100) }' \
        || { echo "ERROR: '$col' is '$val'. Enter percent identity, up to 100 (e.g. 97.7)." >&2; exit 1; }
    awk -v v="$val" 'BEGIN { exit !(v < 50) }' || return 0
    alt=$(awk -v v="$val" 'BEGIN { printf "%g", 100 - v }')
    if awk -v v="$val" 'BEGIN { exit !(v > 0 && v <= 1) }'; then
        if awk -v v="$val" 'BEGIN { exit !(v >= 0.5) }'; then
            conv=$(awk -v v="$val" 'BEGIN { printf "%g", v * 100 }'); how="a fraction identity"
        else
            conv=$(awk -v v="$val" 'BEGIN { printf "%g", (1 - v) * 100 }'); how="a fraction distance"
        fi
        if [ -t 0 ]; then
            printf "\n'%s' is %s, but MAP expects percent identity (e.g. 97.7).\n" "$col" "$val"
            printf "  1) Use %s (%s read as %s)\n  2) Use %s (%s read as percent distance: 100 - %s)\n  3) Stop\n" \
                "$conv" "$val" "$how" "$alt" "$val" "$val"
            printf "%s percent identity, choose [1]: " "$name"
            read -r reply
            case "$reply" in
                ""|1) ;;
                2) conv=$alt ;;
                *) echo "Stopping. Enter percent identity for '$col' in the parameters file." >&2; exit 1 ;;
            esac
        else
            echo "ERROR: '$col' is $val, but MAP expects percent identity (probably $conv, as $val looks like $how)." >&2
            echo "       Fix the parameters file (not asking because this run has no terminal attached)." >&2
            exit 1
        fi
    else
        conv=$alt
        if [ -t 0 ]; then
            printf "\n'%s' is %s, but MAP now expects percent identity (e.g. 97.7, not 2.3).\nUse %s as %s percent identity? [Y/n]: " "$col" "$val" "$conv" "$name"
            read -r reply
            case "$reply" in
                [Nn]*) echo "Stopping. Enter percent identity for '$col' in the parameters file." >&2; exit 1 ;;
            esac
        else
            echo "ERROR: '$col' is $val, but MAP now expects percent identity (e.g. $conv instead of $val)." >&2
            echo "       Fix the parameters file (not asking because this run has no terminal attached)." >&2
            exit 1
        fi
    fi
    printf -v "$var" '%s' "$conv"; echo "******** Using $conv as $name percent identity."
}
check_identity "Intra-OTU Clustering Threshold" otu_id1
check_identity "Inter-OTU Clustering Threshold" otu_id2
awk -v a="$otu_id1" -v b="$otu_id2" 'NR == 4 { $0 = a } NR == 5 { $0 = b } { print }' runinfo.txt > runinfo.tmp && mv runinfo.tmp runinfo.txt

#### Check the reference library named for each marker in the parameters file ('Reference Library')
#### is in the reference directory (--refs) as <name>*.fasta, and report which file each marker uses.
#### The latest BOLDistilled library will be downloaded if specified in parameter file, otherwise a missing library stops the run.
bin_marker_re='COI-5P \(([3-9][0-9]{2}|[1-9][0-9]{3,}) bp\)'
find_reflibs() {
    reflib_missing=()
    while IFS=$'\t' read -r lib markers; do
        matches=( "$reference_lib_dir/$lib"*.fasta )
        if [ -z "$lib" ]; then
            echo "ERROR: 'Reference Library' is blank for ${markers} in the parameters file." >&2
            exit 1
        elif [ ! -e "${matches[0]}" ]; then
            reflib_missing+=( "$lib" )
        elif [ "${#matches[@]}" -gt 1 ]; then
            echo "ERROR: Reference Library '${lib}' (${markers}) matches more than one file in ${reference_lib_dir}:" >&2
            printf '           %s\n' "${matches[@]##*/}" >&2
            echo "       Make the name in the parameters file specific enough to match just one." >&2
            exit 1
        elif [ "$1" = report ]; then
            echo "Using reference library for ${markers}: ${matches[0]##*/}"
            #### BIN matching (COI-5P of 300 bp or more) searches <library>*vsearch; with two such files both would go to vsearch
            if [[ "$markers" =~ $bin_marker_re ]]; then
                bin_idx=( "$reference_lib_dir/${lib%_SEQUENCES_sintax}"*vsearch )
                if [ "${#bin_idx[@]}" -gt 1 ]; then
                    echo "ERROR: Reference Library '${lib}' (${markers}) matches more than one BIN index (*vsearch) in ${reference_lib_dir}:" >&2
                    printf '           %s\n' "${bin_idx[@]##*/}" >&2
                    echo "       Keep only one of them in that directory." >&2
                    exit 1
                elif [ -e "${bin_idx[0]}" ]; then
                    echo "Using BIN index for ${markers}: ${bin_idx[0]##*/}"
                fi
            fi
        fi
    done < <(awk -F'\t' 'NR > 1 { k = $12; m = $8 " (" $11 " bp)"; if (!((k, m) in seen)) { seen[k, m]; if (k in ord) lst[k] = lst[k] ", " m; else { ord[k] = ++n; lst[k] = m } } }
                         END { for (k in ord) o[ord[k]] = k; for (i = 1; i <= n; i++) print o[i] "\t" lst[o[i]] }' "mapping_${runid}.txt")
}
find_reflibs
for lib in "${reflib_missing[@]}"; do
    if [[ "$lib" == BOLDistilled* ]] && [ -z "$reflib_downloaded" ]; then
        echo "Reference library '${lib}' not found in ${reference_lib_dir}. MAP will download the latest BOLDistilled release."
        mkdir -p "$reference_lib_dir" || { echo "ERROR: cannot create reference directory '${reference_lib_dir}'." >&2; exit 1; }
        reflib_tmp="$(mktemp -d)"
        curl -fSL https://us-sea-1.linodeobjects.com/boldistilled/sintax.zip -o "$reflib_tmp/sintax.zip" \
            && python -m zipfile -e "$reflib_tmp/sintax.zip" "$reflib_tmp" \
            && mv "$reflib_tmp"/sintax/* "$reference_lib_dir"/ \
            || { echo "ERROR: BOLDistilled download failed (is there an internet connection?)." >&2; rm -rf "$reflib_tmp"; exit 1; }
        rm -rf "$reflib_tmp"
        reflib_downloaded=1
    fi
done
find_reflibs report
if [ "${#reflib_missing[@]}" -gt 0 ]; then
    echo "ERROR: reference library not found in ${reference_lib_dir}: ${reflib_missing[*]}" >&2
    echo "       MAP looks for <Reference Library>*.fasta, so give the start of the file name, without '.fasta'." >&2
    echo "       .fasta files in that directory:" >&2
    fasta_here=( "$reference_lib_dir"/*.fasta )
    if [ -e "${fasta_here[0]}" ]; then printf '           %s\n' "${fasta_here[@]##*/}" >&2; else echo "           (none)" >&2; fi
    exit 1
fi


#### Extract forward and reverse UMIs from mapping file

awk -F'\t' -v err1="$error_umi1" -v err2="$error_umi2" -v umi_ov=$umi_overlap_min '
NR>1 && $6!="" && $6!="NA" && $7!="" && $7!="NA" {
    key = $6 FS $7
    if (!(key in seen)) {
        seen[key]=1
        f[++n]=$6
        r[n]=$7
        fnum[n]= int(length($6) * umi_ov)
        rnum[n]= int(length($7) * umi_ov)
    }
}
END {
    for (i=1;i<=n;i++)
        print ">"f[i]"\n"f[i]";min_overlap="fnum[i]";max_error_rate=" err1 > "fwd_umis.fasta"
    close("fwd_umis.fasta")
    for (i=1;i<=n;i++)
        print ">"r[i]";min_overlap="rnum[i]";max_error_rate=" err2 "\n"r[i] > "rev_umis.fasta"
}
' mapping_${runid}.txt

seqtk seq -r -c rev_umis.fasta > rev_umis_rc_raw.fasta
rm rev_umis.fasta

awk '
NR % 2 == 1 {
    # header line
    split($0, a, ";")
    print a[1]
    suffix = (length(a) > 1 ? ";" a[2] ";" a[3] : "")
    next
}
{
    # sequence line
    print $0 suffix
}
' rev_umis_rc_raw.fasta > rev_umis_rc.fasta
rm rev_umis_rc_raw.fasta

#### Make linked primers file.
paste fwd_umis.fasta rev_umis_rc.fasta \
|   awk '
    {
    print $1 "..." $2
    }
' > linked_umis.fasta

#### Calculate minimum length of fwd and rev UMIs
min_umi_len_fwd=$(awk 'NR>1 {print length($0)}' fwd_umis.fasta | sort -n | head -1)
min_umi_len_rev=$(awk 'NR>1 {print length($0)}' rev_umis_rc.fasta | sort -n | head -1)

#######################################################################
############ STEP 3a: Merge PE reads (Illumina only) ##################
#######################################################################

#### Reuse all.fastq.gz from a previous run (to save time for repeat analysis) only if it was made from the same
#### input files: their names and sizes are recorded in all.fastq.gz.inputs when all.fastq.gz is written.
input_signature=$(for f in $fastq_file; do printf '%s\t%s\n' "$(basename "$f")" "$(stat -L -c %s "$f" 2>/dev/null || stat -L -f %z "$f")"; done)
match=0
if [ -f all.fastq.gz ] && [ -f all.fastq.gz.inputs ] && [ "$(cat all.fastq.gz.inputs)" = "$input_signature" ]; then
    match=1
fi

#### Merge paired-end reads (PAIRED-END READS only)
if [ "$pe_reads" -eq 1 ]; then #if already a copy of all.fastq.gz present, skip this step. must be merged fastq of same input files!
    if [ "$match" = "1" ]; then
        #### Decompress, but keep all.fastq.gz 
        echo -e ****** "decompressing all.fastq.gz"
        pigz -d -k -p $cores all.fastq.gz
    else
        if [ -f all.fastq.gz ]; then
            echo "WARNING: all.fastq.gz exists but was not made from these input files. Renaming to OLD_all.fastq.gz and re-merging."
            mv all.fastq.gz OLD_all.fastq.gz
        fi
        #### Get read1 and read2 from fastq files. must follow either _R1* / _R2* OR _1.fastq.gz /_2.fastq.gz convention.
        read1=( $(ls $fastq_file 2>/dev/null | grep -E '_R1[_.]|_1\.fastq') )
        read2=( $(ls $fastq_file 2>/dev/null | grep -E '_R2[_.]|_2\.fastq') )

        if [ ${#read1[@]} -eq 0 ] || [ ${#read2[@]} -eq 0 ]; then
            echo "ERROR: could not find paired R1/R2 files matching --fastq '$fastq_file'." >&2
            echo "       Files must follow the _R1_/_R2_ or _1.fastq/_2.fastq naming convention." >&2
            exit 1
        fi

        #### Merge paired end reads
        echo -e "******** Merging paired-end reads..."
        echo "   R1: ${read1[0]}"
        echo "   R2: ${read2[0]}"
        vsearch --fastq_mergepairs "${read1[0]}" -reverse "${read2[0]}" -fastqout all.fastq --threads $cores --log log.merge.txt

        if [ ! -s all.fastq ]; then
            echo "ERROR: Merge produced no assembled reads. See log.txt." >&2
            exit 1
        fi

        #### Delete discarded and unassembled paired-end reads
        rm -f $runid".discarded.fastq" $runid".unassembled.forward.fastq" $runid".unassembled.reverse.fastq"
    fi
fi

#######################################################################
####### STEP 3b: Concatenate raw fastq file (if not pair-ends) ########
#######################################################################

#### Merge FASTQ files into single file
if [ "$pe_reads" -eq 0 ]; then
    echo -e "******** Merging FASTQ files..."

    # Decompress and concatenate all FASTQ files into single file.
    echo $fastq_file | tr ' ' '\n' | xargs pigz -p $cores -dc > all.fastq2
    
    # Remove any extra text from sequence headers
    awk '{if(NR%4==1) sub(/\t.*/, "", $0); print}' all.fastq2 > all.fastq
    rm all.fastq2
fi

#######################################################################
############## STEP 4: Filter, demultiplex, primer trim ###############
#######################################################################

fd_want=65536
fd_hard=$(ulimit -Hn 2>/dev/null || echo "$fd_want")
[ "$fd_hard" = "unlimited" ] && fd_hard=$fd_want
[ "$fd_want" -gt "$fd_hard" ] && fd_want=$fd_hard
ulimit -n "$fd_want" 2>/dev/null
fd_now=$(ulimit -n)
umi_pairs=$(awk -F'\t' 'NR>1 && $6!="" && $7!="" {print $6"\t"$7}' "mapping_${runid}.txt" | sort -u | wc -l)
fd_need=$(( umi_pairs + 16 + 8 * cores ))
echo "Open-file limit: $fd_now (need about $fd_need: $umi_pairs UMI pairs on $cores cores)"
if [ "$fd_now" -lt "$fd_need" ]; then
    echo "ERROR: open-file limit ($fd_now) is too low: $umi_pairs UMI pairs on $cores cores need about $fd_need." >&2
    echo "       cutadapt would abort partway and silently drop the last samples." >&2
    echo "       Raise it on the container, e.g. in compose.yaml:" >&2
    echo "           ulimits:" >&2
    echo "             nofile: {soft: 65536, hard: 65536}" >&2
    echo "       or run docker with --ulimit nofile=65536:65536" >&2
    exit 1
fi

#### Count raw reads, write to readcounts file.
seqkit stats -T all.fastq | awk 'NR==2 {print "Raw Reads\t"$4}' > "${runid}_readcounts.txt"

#### Remove reads with low quality scores, and primer dimer forming reads that are outliers on the size distribution.
if [ "$pe_reads" -eq 1 ]; then 
    vsearch --fastq_filter all.fastq --fastq_maxee $maxee --fastqout all_filt.fastq
else
    chopper -q $minqual --minlength $min_read_and_primer_length --maxlength $max_read_and_primer_length < all.fastq > all_filt.fastq
fi

#### Save a copy of all.fastq.gz (for now)
if [ "$match" = "1" ]; then
    echo -e "******** all.fastq.gz found, skipping..."
else
    pigz -f -p $cores -k all.fastq
    printf '%s\n' "$input_signature" > all.fastq.gz.inputs
fi
rm all.fastq

#### Demultiplex forward UMIs at 5' end 
echo -e "******** Demultiplexing reads..."

##### Evaluate whether the UMIs provided are symmetrical or asymmetrical.
if [ $(diff <(awk -F'\t' 'NR>1 {print $6}' mapping_"$runid".txt) \
           <(awk -F'\t' 'NR>1 {print $7}' mapping_"$runid".txt) | wc -l) -gt 0 ]; then
    symm="asymmetrical UMIs"
    echo "$symm"
else
    symm="symmetrical UMIs"
    echo "$symm"
fi

#### Extract forward and reverse primers from mapping file. Function to handle all permutations of primers.

awk -F'\t' -v err1="$error_primer1" -v err2="$error_primer2" -v prim_ov=$primer_overlap_min -v rcfile="rc_primers_${runid}.txt" '
function trim(s) { gsub(/^[ \t\r]+/, "", s); gsub(/[ \t\r]+$/, "", s); return s }
BEGIN {
    while ((getline line < rcfile) > 0) { split(line, p, "\t"); rcpair[trim(p[1]) SUBSEP trim(p[2])] = 1 }
    close(rcfile)
}
NR>1 && $4!="" && $4!="NA" && $5!="" && $5!="NA" {
    isrc = ((trim($4) SUBSEP trim($5)) in rcpair) ? 1 : 0
    nf = split($4, F, ",")
    nr = split($5, R, ",")
    for (a = 1; a <= nf; a++) {
        fs = trim(F[a]); if (fs == "" || fs == "NA") continue
        for (b = 1; b <= nr; b++) {
            rs = trim(R[b]); if (rs == "" || rs == "NA") continue
            key = fs SUBSEP rs
            if (!(key in seen)) {
                seen[key] = isrc + 1
                n++
                f[n] = fs
                r[n] = rs
                m[n] = isrc
                fnum[n] = int(length(fs) * prim_ov)
                rnum[n] = int(length(rs) * prim_ov)
            } else if (seen[key] != isrc + 1) {
                conflict = conflict "\n    " fs " / " rs
            }
        }
    }
}
END {
    if (conflict != "") {
        print "ERROR: primer pair(s) listed both with and without \"Reverse Complement\" in Dictionary Update:" conflict > "/dev/stderr"
        exit 1
    }
    for (i=1;i<=n;i++)
        print ">"f[i] (m[i] ? "__rc" : "") "\n"f[i]";min_overlap="fnum[i]";max_error_rate=" err1 > "fwd_primers.fasta"

    for (i=1;i<=n;i++)
        print ">"r[i]";min_overlap="rnum[i]";max_error_rate=" err2 "\n"r[i] > "rev_primers.fasta"
}
' mapping_"${runid}.txt" || exit 1

seqtk seq -r -c rev_primers.fasta > rev_primers_rc_raw.fasta
rm rev_primers.fasta

awk '
NR % 2 == 1 {
    # header line
    split($0, a, ";")
    print a[1]
    suffix = (length(a) > 1 ? ";" a[2] ";" a[3] : "")
    next
}
{
    # sequence line
    print $0 suffix
}
' rev_primers_rc_raw.fasta > rev_primers_rc.fasta
rm rev_primers_rc_raw.fasta

#### Make linked primers file.
paste fwd_primers.fasta rev_primers_rc.fasta \
|   awk '
    {
    print $1 "..." $2
    }
' > linked_primers.fasta


rc_rows=0
if [ -s "rc_primers_${runid}.txt" ]; then
    rc_rows=$(awk 'END {print NR}' "rc_primers_${runid}.txt")
fi
primer_tag=()
if [ "$rc_rows" -gt 0 ]; then
    if [ "$symm" = "symmetrical UMIs" ]; then
        echo "ERROR: 'Reverse Complement' rows are not supported with symmetrical UMIs." >&2
        echo "       The single-UMI rescue step rewrites read headers, losing the orientation tag." >&2
        exit 1
    fi
    primer_tag=(--rename "{header} lp={adapter_name}")
fi

#### Orient sequences by searching the primers. This will make primers, umis, and other non-amplicon seqs lowercase. 
if [ "$pe_reads" -eq 1 ]; then # No reverse complementing for Illumina
    cutadapt -j $cores \
        -g file:linked_primers.fasta \
        --action=lowercase \
        "${primer_tag[@]}" \
        -o "${runid}"_g_link_primer.fastq \
        all_filt.fastq 
    else #### Allow reverse complementing for non-Illumina
        cutadapt -j $cores \
        -g file:linked_primers.fasta \
        --action=lowercase \
        "${primer_tag[@]}" \
        -o "${runid}"_g_link_primer.fastq \
        all_filt.fastq \
        --revcomp    
fi

rm all_filt.fastq

#### Add info to readcounts file.
seqkit stats -T "${runid}"_g_link_primer.fastq | awk 'NR==2 {print "After removing primer dimers\t"$4}' >> "${runid}_readcounts.txt"

#### Demultiplex using linked UMIs.
cutadapt -j $cores \
    -g file:linked_umis.fasta \
    --action=trim \
    -o {name}.fastq \
    "${runid}"_g_link_primer.fastq \
    --untrimmed-output "${runid}"_unt.fwd.fastq
if [ $? -ne 0 ]; then
    echo "ERROR: demultiplexing failed. Results would be incomplete, so stopping here." >&2
    exit 1
fi

#### Get read count of demultiplexed reads with linked UMIs
sum=0
for k in *'>'*.fastq; do
    sum=$((sum + $(echo $(cat "$k" | wc -l)/4 | bc)))
done
echo $sum | awk '{print "With linked UMIs" "\t" $1}' >> "${runid}_readcounts.txt"


##################################
##### if symmetrical UMIS... #####
##################################

if [ "$symm" = "symmetrical UMIs" ]; then
    echo -e "******** Symmetrical UMIs detected ... "
#### Here, prepare the single, unlinked symmetrical UMIs (0-X or X-0). Start with the fwd UMIs.
    cutadapt -j $cores \
        -g file:fwd_umis.fasta \
        --action=none \
        -o mark_fwd_untrim.fastq \
        "${runid}"_unt.fwd.fastq \
        --rename {adapter_name}_fwd_sing \
        --untrimmed-output "${runid}"_fwd_leftover_untrim.fasta 

#### Repeat UMI prep for demultiplexing on reverse UMIs.
    cutadapt -j $cores \
        -a file:rev_umis_rc.fasta \
        --action=none \
        -o mark_rev_untrim.fastq \
        "${runid}"_unt.fwd.fastq \
        --rename {adapter_name}_rev_sing \
        --untrimmed-output "${runid}"_rev_leftover_untrim.fasta
    
#### Combine all seqs where UMIs were found. 
    cat mark_fwd_untrim.fastq mark_rev_untrim.fastq > mark_all_untrim.fastq
    rm mark_fwd_untrim.fastq mark_rev_untrim.fastq


#### Since all the linked symmetrical UMIs have been demultiplexed, all other "linked" UMIs are tag switched. Remove any duplicate (tag-switched) reads. 


#### Remove the first of the duplicates and create file showing which sequences these are.
    seqkit seq -s -w 0 mark_all_untrim.fastq | sort | uniq -d > dup_seqs.txt

#### Remove any read whose sequence matches a duplicate sequence
    awk '
    NR==FNR { dups[$1]=1; next }
    /^@/ { header=$0; getline seq; getline plus; getline qual }
    !(seq in dups) { print header "\n" seq "\n" plus "\n" qual }
    ' dup_seqs.txt mark_all_untrim.fastq |   seqkit replace -p '^.*_([^_]+_[^_]+_[^_]+)$' -r '$1'   > mark_uniq_ref.fastq

    seqkit split -i mark_uniq_ref.fastq 
    
    #### Get count of reads with single forward UMI
    (
    sum=0
    for k in mark_uniq_ref.fastq.split/*_fwd_sing.fastq; do
        sum=$((sum + $(echo $(cat "$k" | wc -l)/4 | bc)))
    done
    echo $sum | awk '{print "Forward-only symmetric UMIs" "\t" $1}' >> "${runid}_readcounts.txt"
    ) &

    #### Get count of reads with single reverse UMI
    (
    sum=0
    for k in mark_uniq_ref.fastq.split/*_rev_sing.fastq; do
        sum=$((sum + $(echo $(cat "$k" | wc -l)/4 | bc)))
    done
    echo $sum | awk '{print "Reverse-only symmetric UMIs" "\t" $1}' >> "${runid}_readcounts.txt"
    ) &
    wait

    sanitized_name_index="name_map.tsv"
    tail -n +2 "mapping_${runid}.txt" | tr '\t' '\037' |
    while IFS=$'\037' read -r plt well samp fwdp revp fwdu revu marker minlen maxlen amplen _rest; do

        #### List all possible original filenames
        demux_f=(
            "${fwdu}...>${revu}.fastq"
            "mark_uniq_ref.fastq.split/mark_uniq_ref.part_${fwdu}_fwd_sing.fastq"
            "mark_uniq_ref.fastq.split/mark_uniq_ref.part_${revu}_rev_sing.fastq"
        )

        #### Assign new filename
        new="${samp}_${marker}_${amplen}bp.fastq.tmp"
        > "$new"  # truncate/create

        for old in "${demux_f[@]}"; do
            if [[ -f "$old" ]]; then
                cat "$old" >> "$new"
                rm "$old"
            fi
        done

        #### Sanitize sample name
        sanitized="${samp//#/-}"

        #### Append mapping
        printf "%s\t%s\n" "$samp" "$sanitized" >> "$sanitized_name_index"

    done
    rmdir mark_uniq_ref.fastq.split

    rm  *_sing_UMI_unt_marked.fasta *_all_untrim.fastq  \
    *_fwd_leftover_untrim.fasta *_rev_leftover_untrim.fasta mark*.fastq dup_seqs.txt


else

##################################
##### if asymmetrical UMIS... ####
##################################
    echo -e "******** Asymmetrical UMIs detected ... "

#### Change the fastq file names to match the samples
    sanitized_name_index="name_map.tsv"
    
    tail -n +2 "mapping_${runid}.txt" | tr '\t' '\037' | while IFS=$'\037' read -r plt well samp fwdp revp fwdu revu marker minlen maxlen amplen _rest; do
    #### Original filename based on UMI mapping
        old="$(echo "${fwdu}...>${revu}.fastq" | tr -d '[:space:]')"

    #### New filename: append marker and amplicon length to make unique
        new="${samp}_${marker}_${amplen}bp.fastq.tmp"
        new_samp_only="${samp}"

        if [[ -f "$old" ]]; then
           mv -- "$old" "$new"
        fi

    #### Create sanitized filename for mapping: replace # with -
        sanitized="${new_samp_only//#/-}"

    #### Append to name_map.tsv: first column is sample, second is sanitized filename
        echo -e "${samp}\t${sanitized}" >> "$sanitized_name_index"
    done
fi

#### Remove the temporary ".tmp" suffix (will keep marker_amp in filename for uniqueness)
rename 's/\.tmp$//' *.tmp
rm *g_link_primer.fastq *.fasta *unt.fwd.fastq

#### Remove any FASTQ files with 0 reads
find . -type f -name "*.fastq" -size 0 -delete
tar -cf - *.fastq | pigz -p $cores > Individual_Raw_Fastq_Files.tar.gz

#### Convert to fasta and rename read headers to shorter versions (if spaces in raw read headers)
if [ "$rc_rows" -gt 0 ]; then
    #### Also reverse-complement reads tagged with a 'Reverse Complement' linked primer. Case retained; strip_lower still removes lowercase UMI/primers.
    cat > orient_reads.awk <<'AWK'
BEGIN { from = "ACGTNacgtnRYKMBVDHSWrykmbvdhsw"; to = "TGCANtgcanYRMKVBHDSWyrmkvbhdsw" }
/^>/  { flip = ($0 ~ / lp=[^ ]*__rc/); sub(/ .*/, ""); print; next }
flip  { s = ""; for (i = length($0); i > 0; i--) { c = substr($0, i, 1); j = index(from, c); s = s (j ? substr(to, j, 1) : c) }; print s; next }
      { print }
AWK
    parallel -j $cores '
        seqkit fq2fa {} | awk -f orient_reads.awk > {.}.fasta
    ' ::: *.fastq
    rm -f orient_reads.awk
else
    parallel -j $cores '
        seqkit fq2fa {} | cut -d" " -f1 > {.}.fasta
    ' ::: *.fastq
fi
rm *.fastq

#### Generate heat map of demultiplexed reads by well per plate
echo -e "******** Generating demultiplexing report..."
Rscript "$scripts_dir/1-MAP_heatmap.R" "$PWD" "mapping_${runid}.txt" "$runid"


#### Build job table from mapping file
tail -n +2 "mapping_${runid}.txt" |
awk -F'\t' '{
    fasta = $3 "_" $8 "_" $11 "bp.fasta"
    print fasta, $9, $10
}' OFS='\t' > cutadapt_jobs.tsv

#### Strip lowercase nucleotide function:
strip_lower() {
    infile="$1"
    min="$2"
    max="$3"

    base="${infile%.fasta}"

    #Keep only reads with primers (lowercase. Do UMI and primer trimming by removing all lowercase DNA seqs (these are umis and primers)
    awk 'NR % 2 == 1 { h = $0; next } /[a-z]/ { print h; gsub(/[a-z]/, ""); print }' "$infile" > "${base}.tr.fasta"

    cutadapt -j 1 \
        -m "$min" \
        -M "$max" \
        -o "${base}.fasta" \
        "${base}.tr.fasta"

}
export -f strip_lower
export min_read_and_primer_length max_read_and_primer_length

#### Strip lowercase adapters using the TSV file.
parallel -j "$cores" --colsep '\t' \
    strip_lower {1} {2} {3} :::: cutadapt_jobs.tsv

rm *.tr.fasta cutadapt_jobs.tsv

#### Organize FASTA files by marker/amplicon length
tail -n +2 "mapping_${runid}.txt" | tr '\t' '\037' |
while IFS=$'\037' read -r plt well samp fwdp revp fwdu revu marker min max amplen _rest; do
    fasta_file="${samp}_${marker}_${amplen}bp.fasta"
    dest="${marker}_${amplen}bp"

    if [[ -f "$fasta_file" ]]; then
        mkdir -p "$dest"
        mv "$fasta_file" "$dest"/
    else
        echo "Warning: $fasta_file does not exist and likely failed to yield any reads"
    fi
done

#### Replace '#' in filenames with '-' to avoid issues, and store original and sanitized names in an index file
find . -depth -name '*#*' | while read -r f; do
    newname="${f//#/-}"   # replace all # with -
    mv "$f" "$newname"
done

#### Make output dir
mkdir -p ./output

#~#~#~#~#~#~#~#~#~#~#~#~#~#~##~#~#~#
#~#~#~#~ MARKER FOR LOOP #~#~#~#~#~#
#~#~#~#~#~~#~#~#~#~#~#~#~#~#~#~#~#~#

#### Failed steps are given folders with '_INCOMPLETE' suffix and the run continues with the next marker.
incomplete_markers=()
#### BIN matching loads the whole index into memory, which is currently about 5-6.5 GB for BOLDistilled reference database. Warn user if memory allotment is too small.
bin_mem_check() {   # $1 = index size in bytes, $2 = description for the message
    [ "${mem_total_kb:-0}" -gt 0 ] || return 0
    local need_kb=$(( $1 / 1024 )) need_gb avail_gb
    need_gb=$(awk -v k="$need_kb" 'BEGIN { printf "%.1f", k / 1048576 }')
    avail_gb=$(awk -v k="$mem_total_kb" 'BEGIN { printf "%.1f", k / 1048576 }')
    if [ "$need_kb" -ge "$mem_total_kb" ]; then
        echo "ERROR: BIN matching loads ${2} (~${need_gb} GB) into memory, but only ${avail_gb} GB is available to MAP." >&2
        echo "       Give Docker more memory (Docker Desktop: Settings > Resources > Memory)." >&2
        return 1
    elif [ $(( need_kb * 115 / 100 )) -ge "$mem_total_kb" ]; then
        echo "WARNING: BIN matching loads ${2} (~${need_gb} GB) into memory, and ${avail_gb} GB is available to MAP;"
        echo "         the search may be stopped for lack of memory. Giving Docker 1-2 GB more avoids this."
    fi
    return 0
}

marker_incomplete() {
    echo "ERROR: $1 failed for ${dirname}; skipping the rest of this marker (its files are in output/${dirname}_INCOMPLETE)." >&2
    incomplete_markers+=("${dirname}: $1")
    cd "$working_dir" || exit 1
    mv "${marker_dir%/}" "./output/${dirname}_INCOMPLETE"
}

for marker_dir in */; do
     #### Skip unwanted directory
    [[ "$marker_dir" == "Individual_Raw_Fasta_Files/" ]] && continue
    [[ "$marker_dir" == "output/" ]] && continue

    #### Skip any folder that doesn't have <marker>_<lenght>bp naming convention.
    [[ "${marker_dir%/}" =~ ^.+_[0-9]+bp$ ]] || {
        echo "Skipping non-marker folder: ${marker_dir%/}"
        continue
    }

    echo "=== Processing marker folder: ${marker_dir%/} ==="
    
    #### Move into the marker folder, initialize some variables, and make OTU component read folder
    cd "$marker_dir" || continue
    dirname=$(basename "$PWD")
    marker="${dirname%_*}"
    ampsize="${dirname##*_}"
    ampsize="${ampsize%bp}" 

    #### Strip the marker_amp tags from filenames, then lookup the reference library for this marker_ampsize comination
    for f in *.fasta; do
        newname="$(echo "$f" | sed -E "s/_${marker}_${ampsize}bp\.fasta$/.fasta/")"
        mv "$f" "$newname"
    done

    reflib="$(awk -F'\t' -v m="$marker" -v a="$ampsize" 'NR>1 && $8==m && $11==a {print $12; exit}' "../mapping_${runid}.txt")"
    db_path=$(ls -d $reference_lib_dir/"$reflib"*.fasta)

    #### Create directory to store OTU component reads if necessary
    if [ "$componentreads" -eq 1 ]; then
        mkdir -m 777 "$runid"_"$marker"_"$ampsize"_OTU_Component_Reads
    fi
    
    # Print correct reference lib at the end of the run
    ref_file=$(ls -1 "$reference_lib_dir/$reflib"*.fasta 2>/dev/null | head -n1)

    # filename only, then strip extensions (e.g. .fasta, .SEQUENCES_sintax.fasta -> base name)
    ref_name=$(basename "$ref_file")          # e.g. BOLDistilled_COI_Jan2026_SEQUENCES_sintax.fasta
    ref_name=${ref_name%.fasta}               # drop trailing .fasta or .fa
    ref_name=${ref_name%.fa}                  

    # write a marker logfile
    marker_log="${marker}_${ampsize}bp.log"
    {
        echo "Run name:           ${runid}"
        echo "Marker:             ${marker}"
        echo "Amplicon length:    ${ampsize} bp"
        echo "Reference library:  ${ref_name:-unknown}"
    } > "$marker_log"

#####################
##### Run task1 #####
#####################


    #### Export everything task1 needs
    export -f task1 process_fasta process_otu
    export cores ampsize minreads componentreads otu_id1 runid marker pe_reads Ill_chimera_check Ill_abskew Ill_mindiv minsize_unoise

    fasta_files=( *.fasta )
    last_fasta="${fasta_files[-1]}"

    #### Parallel memory optimization: ####
    #### Autocalculate # of samples that can run at once without running out of RAM. Use defaults if memory is not able to be detected.
    ####

    jobs=$cores
    job_mem=0
    mem_gate=0

    if [ "$mem_budget" -ge 1 ]; then
        if [ "$mem_per_job" = auto ]; then
            biggest_mb=$(du -m *.fasta 2>/dev/null | sort -rn | head -1 | cut -f1)
            [ -z "$biggest_mb" ] && biggest_mb=1
            job_mem=$(( (biggest_mb * mem_per_job_mult + 1023) / 1024 ))
        else
            job_mem=$mem_per_job
        fi
        [ "$job_mem" -lt 1 ] && job_mem=1

        if [ "$job_mem" -gt "$mem_budget" ]; then
            echo "WARNING: one sample may need ${job_mem}GB of RAM, but only ${mem_budget}GB is usable."
            echo "         MAP will run one sample at a time. Close other programs, or lower --mem_to_leave."
            job_mem=$mem_budget
        fi

        jobs=$(( mem_budget / job_mem ))
        [ "$jobs" -lt 1 ] && jobs=1
        [ "$jobs" -gt "$cores" ] && jobs=$cores

        # Parallel won't start job while available memory sits below safety net value.
        mem_gate=$(( mem_budget / 4 ))
        [ "$mem_gate" -lt 1 ] && mem_gate=1
        [ "$mem_gate" -gt "$job_mem" ] && mem_gate=$job_mem
    fi

    if [ "$job_mem" -gt 0 ]; then
        echo -e "******** Clustering $jobs sample(s) at a time (~${job_mem}GB each, ${mem_budget}GB usable)"
    else
        echo -e "******** Clustering $jobs sample(s) at a time"
    fi

    #### Parallel memory optimization END
    ####

    #### Run task1 in parallel
    parallel -j "$jobs" --halt now,fail=1 task1 {} ::: *.fasta
    # Run check to see if 'parallel' stopped
    if [ $? -ne 0 ]; then
        echo "ERROR: clustering failed for at least one sample (see the message above). If memory ran out, raise --mem_per_job to run fewer samples run at once." >&2
        exit 1
    fi

    #### Run the global cleanup once
    echo "Running global cleanup step..."
    ls | grep -E '^[^\.]+$' | grep -v -f keep.txt | xargs rm
    rm keep.txt

    
    #### Delete files with 0 bytes
    find . -type f -name "*.fasta" -size 0 -exec rm -f {} +

    if [ "$componentreads" -eq 1 ]; then
        # Rename OTU component read files
        find ./"$runid"_"$marker"_"$ampsize"_OTU_Component_Reads/ -type f -name '*ComponentReads.fasta' -exec rename 's/[=]/-/g' {} +
        find ./"$runid"_"$marker"_"$ampsize"_OTU_Component_Reads/ -type f -name '*ComponentReads.fasta' -exec rename 's/[|]/_/g' {} +
    fi

    #### Merge all OTUs into a single master file
    seqkit seq *consensus2.fasta > all_otus_raw_consensus.fasta
    rm -f *consensus2.fasta *.chimeras.fasta

    #### Change OTU sequence names from |reads-n to ;size=n for subsequent size sorting
    sed '/^>/ s/|reads-/;size=/g' all_otus_raw_consensus.fasta > all_otus1_corrected_otus.fasta2

#######################################################################
################## STEP 6: Run-wide OTU clustering #####################
#######################################################################

    #### Cluster into run-wide OTUs
    vsearch --cluster_size all_otus1_corrected_otus.fasta2 \
        --id "$(awk -v p="$otu_id2" 'BEGIN { printf "%.6f", p/100 }')" \
        --consout all_otus_consensus.fasta \
        --iddef 3 \
        --threads $cores \
        --sizein \
        --sizeout \
        --uc all_otus_cluster_info.uc \
        || { marker_incomplete "step 6 (run-wide clustering)"; continue; }

    #### Reformat run-wide OTU info
    Rscript "$scripts_dir/2-MAP_runwideotuformat.R" "$PWD" \
        || { marker_incomplete "step 6 (2-MAP_runwideotuformat.R)"; continue; }

    rm all_otus_cluster_info.uc 

    #### Convert run-wide OTUs to single-line FASTA
    awk '{if(NR==1) {print $0} else {if($0 ~ /^>/) {print "\n"$0} else {printf $0}}}' all_otus_consensus.fasta > all_otus_consensus.fasta2
    rm all_otus_consensus.fasta

#######################################################################
############ STEP 7: Chimera check (only for long read) ###############
#######################################################################

    #### Chimera screen using UCHIME (only if ampsize is >= 200 bp)
    if [[ "$ampsize" -ge 200 && "$pe_reads" -eq 0 ]]; then
        echo -e "******** Performing chimera screen..."
        vsearch --uchime_denovo all_otus_consensus.fasta2 \
        --chimeras all_otus_consensus.chimeras.fasta \
        --nonchimeras all_otus_consensus.fasta \
        --fasta_width 0 \
        --abskew $LR_abskew \
        --mindiv $LR_mindiv \
        || { marker_incomplete "step 7 (chimera screen)"; continue; }
    else
        mv all_otus_consensus.fasta2 all_otus_consensus.fasta
    fi

    #### Remove from master table the chimeric OTUs
    if [ -s all_otus_consensus.chimeras.fasta ]; then
        echo -e "******** Removing chimeric OTUs from master table..."
        grep '^>' all_otus_consensus.chimeras.fasta | sed 's/^>//; s/;.*//' | sort -u > chimera_otu_ids.txt
        awk -F'\t' '
            NR==FNR { chim[$0]=1; next }
            FNR==1  { print; next }
            { key=$6; sub(/;.*/, "", key); if (!(key in chim)) print }
        ' chimera_otu_ids.txt all_otus_run_wide_OTU_info.txt > all_otus_run_wide_OTU_info.nochim.txt
        mv all_otus_run_wide_OTU_info.nochim.txt all_otus_run_wide_OTU_info.txt
        echo "   Removed $(wc -l < chimera_otu_ids.txt) chimeric run-wide OTUs from master table"
        rm -f chimera_otu_ids.txt
    else
        echo "******** No chimeras to remove from master table."
    fi

#######################################################################
################### STEP 8: Sequence correction #######################
#######################################################################

    threads=$cores
    export THREADS=$threads
    export ref_seq_corr
    vsearch_exe=$(which vsearch)
    export vsearch_exe

    if [[ "$marker" == "COI-5P" && "$ampsize" -ge 500 ]]; then
        echo "******** Sequence-correcting OTU consensus sequences..."
        python "$scripts_dir/3-MAP_sequence_correction.py" "all_otus" "$PWD" \
            || { marker_incomplete "step 8 (3-MAP_sequence_correction.py)"; continue; }
    else
        mv "all_otus_consensus.fasta" "all_otus_corrected_otus.fas"
    fi 
#######################################################################
################## STEP 9: Identify run-wide OTUs #####################
#######################################################################

    db_path=$(ls -d $reference_lib_dir/"$reflib"*.fasta)

    #### Identify OTUs using sintax
    #### --sintax_randseed: a fixed seed makes the bootstrap confidences reproducible, which vsearch only guarantees on 1 thread
    if [ "$sintax_randseed" -gt 0 ]; then
        sintax_threads=1
        sintax_seed_opt=(--randseed "$sintax_randseed")
        echo "******** SINTAX seeded with --randseed $sintax_randseed (1 thread, reproducible confidences)"
    else
        sintax_threads=$cores
        sintax_seed_opt=()
    fi
    vsearch --sintax all_otus_corrected_otus.fas \
        -db $db_path \
        -tabbedout temp_sintax_output.txt \
        -strand plus \
        -sintax_cutoff $sintax_cutoff \
        "${sintax_seed_opt[@]}" \
        -threads $sintax_threads \
        || { marker_incomplete "step 9 (SINTAX)"; continue; }

#######################################################################
######################## STEP 10: Remove contaminants #########################
#######################################################################

    #### De-noise data
    echo -e "******** Removing contaminants ..."
    Rscript "$scripts_dir/4-RemoveContaminants.R" "$PWD" "$runid" "$marker" $ampsize $min_rep_prop $high_dens_prop $alpha_default $alpha_quantile $k_multiplier "../mapping_${runid}.txt" \
        || { marker_incomplete "step 10 (4-RemoveContaminants.R)"; continue; }
       
    #### Create a temporary reduced mapping file for this marker/ampsize
    tmp_mapping="temp_mapping_${runid}_${marker}_${ampsize}.txt"
    awk -F'\t' -v m="$marker" -v a="$ampsize" '$8 == m && $11 == a' "../mapping_${runid}.txt" > "$tmp_mapping"

    echo -e "******** Finalizing data..."
    Rscript "$scripts_dir/5-MAP_final_results.R" "$runid" "$marker" $minreads $numreps $ampsize "$PWD" "$reflib" $componentreads $params_file \
        || { marker_incomplete "step 10 (5-MAP_final_results.R)"; continue; }
    rm all_otus_raw_consensus.fasta all_otus1_corrected_otus.fasta2 all_otus_consensus.fasta2 all_otus_consensus.chimeras.fasta
    rm all_otus_consensus.fasta all_otus_run_wide_OTU_info.txt temp.fasta temp_sintax_output.txt df.txt

    if [ "$componentreads" -eq 1 ]; then
        #### Compress OTU component read files
        zip -r -0 "$runid"_"$marker"_"$ampsize"_OTU_Component_Reads.zip "$runid"_"$marker"_"$ampsize"_OTU_Component_Reads && rm -rf "$runid"_"$marker"_"$ampsize"_OTU_Component_Reads
    fi

    #######################################################################
    ############ STEP 11: Perform BIN analysis (if applicable) ############
    #######################################################################

    if [[ "$marker" == "COI-5P" && "$ampsize" -ge 300 ]]; then
        
        vsearch_db=$(ls -d $reference_lib_dir/"${reflib%_SEQUENCES_sintax}"*vsearch)
        
        if [ ! -f "$vsearch_db" ]; then
          #### building the index needs about as much memory as the index, which is ~4.2 x the library's size
          bin_mem_check $(( $(wc -c < "$db_path") * 9 / 2 )) "the index built from ${db_path##*/}" \
              || { marker_incomplete "step 11 (BIN search: not enough memory)"; continue; }
          #### make vsearch reference library from sintax
          echo -e "******** Creating vsearch reference library..."
          #### Name the vsearch DB after the actual dated reference fasta
          #### (e.g. BOLDistilled_COI_Apr2026.vsearch), not the bare $reflib prefix.
          vsearch_name=$(basename "$db_path")
          vsearch_name=${vsearch_name%.fasta}
          vsearch_name=${vsearch_name%.fa}
          vsearch_name=${vsearch_name%_SEQUENCES_sintax}
          cp $db_path $reference_lib_dir/temp_sintax_no_spaces.fasta
          sed '/^>/ s/ /_/g' "$reference_lib_dir/temp_sintax_no_spaces.fasta" > "$reference_lib_dir/temp_sintax_no_spaces.fasta.tmp" \
                && mv "$reference_lib_dir/temp_sintax_no_spaces.fasta.tmp" "$reference_lib_dir/temp_sintax_no_spaces.fasta" || rm -f "$reference_lib_dir/temp_sintax_no_spaces.fasta.tmp"
          vsearch --makeudb_usearch $reference_lib_dir/temp_sintax_no_spaces.fasta --output $reference_lib_dir/"$vsearch_name".vsearch
          vsearch_db=$(ls -d $reference_lib_dir/"${reflib%_SEQUENCES_sintax}"*vsearch)
          rm $reference_lib_dir/temp_sintax_no_spaces.fasta
          [ -f "$vsearch_db" ] || { marker_incomplete "step 11 (building the BIN index)"; continue; }
        fi
        bin_mem_check "$(wc -c < "$vsearch_db")" "the BIN index ${vsearch_db##*/}" \
            || { marker_incomplete "step 11 (BIN search: not enough memory)"; continue; }

        echo -e "******** Performing BIN match..."
        #### Convert FASTA to single-line
        awk '{if(NR==1) {print $0} else {if($0 ~ /^>/) {print "\n"$0} else {printf $0}}}' temp_toBIN.fasta > single_line.fasta
        rm temp_toBIN.fasta
        mv single_line.fasta temp_toBIN.fasta

        #### Identify sequences using VSEARCH
        vsearch --usearch_global temp_toBIN.fasta \
            --db  $vsearch_db \
            --blast6out temp_vsearch_output.txt \
            --id $BIN_percent_ID \
            --maxhits $BIN_maxhits \
            --maxaccepts $BIN_maxaccepts \
            --maxrejects $BIN_maxrejects \
            --threads $cores \
            || { marker_incomplete "step 11 (BIN search)"; continue; }

        #### Remove low-level hits from VSEARCH results
        min_overlap=$(printf "%.0f" "$(echo "$ampsize * 0.75" | bc -l)")
        awk -v min_overlap="$min_overlap" '
            BEGIN { OFS="\t" }
            $4 >= min_overlap { print }
            ' temp_vsearch_output.txt | sort -k1,1 -k3nr -k4nr | awk '!seen[$1]++' > filtered_vsearch_output.txt
        
        #### Take taxonomy of BIN hit from the SINTAX library if BIN index headers do not provide taxonomy info.
        if [ -s filtered_vsearch_output.txt ] && ! grep -q ';tax=' filtered_vsearch_output.txt; then
            echo "BIN index headers carry no taxonomy; taking it from ${db_path##*/}."
            awk -F'\t' 'BEGIN { OFS = "\t" }
                FNR == 1 { f++ }
                f == 1 { split($2, h, "|"); need[h[1]] = 1; next }
                f == 2 { if (/^>/) { id = substr($0, 2); sub(/\|.*/, "", id)
                             if ((id in need) && match($0, /;tax=.*/)) { t = substr($0, RSTART); gsub(/ /, "_", t); tax[id] = t } }
                         next }
                { split($2, h, "|"); if (h[1] in tax) $2 = $2 tax[h[1]]; print }
            ' filtered_vsearch_output.txt "$db_path" filtered_vsearch_output.txt > filtered_vsearch_output.tmp \
                && mv filtered_vsearch_output.tmp filtered_vsearch_output.txt
        fi

        #### Parse hit column into ProcessID and BIN;tax=
        awk -F'\t' 'BEGIN { OFS="\t" } $2 ~ /\|/ { split($2, hit_parts, "|"); print $1, hit_parts[1], hit_parts[2], $3, $4 }' filtered_vsearch_output.txt > parsed_vsearch_output.txt
       
        #### Parse BIN;tax= column into BIN and tax=...
        awk -F'\t' '
        {
            # Split column 3 on semicolon
            split($3, parts, ";")

            bold = parts[1]              # Keep BIN name
            taxpart = ""

            # Find the part beginning with tax=
            for (i in parts) {
                if (parts[i] ~ /^tax=/) taxpart = parts[i]
            }

            gsub(/^tax=/, "", taxpart)   # Remove "tax="

            # Place each rank by its sintax prefix (d: counts as k:), so there are always seven rank
            # columns even when a reference header lacks a rank; %ID and overlap stay in columns 11-12
            delete rank
            n = split(taxpart, ranks, ",")
            for (i = 1; i <= n; i++) {
                if (match(ranks[i], /^[a-z]:/)) {
                    p = substr(ranks[i], 1, 1); if (p == "d") p = "k"
                    rank[p] = substr(ranks[i], 3)
                }
            }

            # Print: original col1/col2, BOLD code, then taxonomy fields, then col4/col5
            printf "%s\t%s\t%s\t", $1, $2, bold

            for (i = 1; i <= 7; i++) {
                printf "%s\t", rank[substr("kpcofgs", i, 1)]
            }

            printf "%s\t%s\n", $4, $5
        }
        ' parsed_vsearch_output.txt > final_output.txt

        #### Add BIN_MATCH column
        awk -F'\t' 'BEGIN { OFS="\t" }
        {
            # Check if column 11 (% ID) >= 97.7
            if ($11 >= 97.7) {
                bin_match = "BIN_MATCH"
            } else {
                bin_match = "NO_MATCH"
            }

            # Add new column at the end
            $(NF+1) = bin_match

            print $0
        }' final_output.txt > final_output_with_bin_match.txt

        #### Add BIN match results to "by sample" results tab in Excel output
        Rscript "$scripts_dir/6-MAP_binmatch.R" "$runid" "$PWD" "$marker" $ampsize \
            || { marker_incomplete "step 11 (6-MAP_binmatch.R)"; continue; }
        
#######################################################################
############# STEP 12: Generate output and html report ################
#######################################################################
        
        #### Generate interactive html file using Quarto
       cat > params.yaml <<EOF
runid: "$runid"
working_dir: "$PWD"
marker: "$marker"
ampsize: $ampsize
numreps: $numreps
param_file: "$params_file"
EOF

        #### Render a copy in the marker folder.
        cp "$scripts_dir/7b-MAP_reporting_with_bins.qmd" . \
            && quarto render 7b-MAP_reporting_with_bins.qmd --execute-params params.yaml \
            || { marker_incomplete "step 12 (HTML report)"; continue; }
        mv 7b-MAP_reporting_with_bins.html "$PWD/MAP Report - "${runid}"_"${marker}"_${ampsize}.html"
        rm -f 7b-MAP_reporting_with_bins.qmd

        #### Tidy up directory
        rm params.yaml temp_vsearch_output.txt filtered_vsearch_output.txt parsed_vsearch_output.txt final_output.txt final_output_with_bin_match.txt temp_toBIN.fasta temp_mapping*.txt   
    else
        #### Generate interactive html file using Quarto
       cat > params.yaml <<EOF
runid: "$runid"
working_dir: "$PWD"
marker: "$marker"
ampsize: $ampsize
numreps: $numreps
param_file: "$params_file"
EOF

        #### Render a copy in the marker folder.
        cp "$scripts_dir/7a-MAP_reporting.qmd" . \
            && quarto render 7a-MAP_reporting.qmd --execute-params params.yaml \
            || { marker_incomplete "step 12 (HTML report)"; continue; }
        mv 7a-MAP_reporting.html "$PWD/MAP Report - "${runid}"_"${marker}"_${ampsize}.html"
        rm -f 7a-MAP_reporting.qmd

        #### Tidy up directory
        rm params.yaml temp_mapping*.txt
    fi

    #### Optional add-on (--top_hit): closest reference hit per OTU, appended as the last columns of the finished
    #### results (Excel + TSV). A failure here leaves the results as they were and does not stop the run.
    if [ "$top_hit" -eq 1 ]; then
        echo -e "******** Adding top reference hits (--top_hit)..."
        python "$scripts_dir/8-MAP_top_hits.py" --ref "$db_path" --results_dir . --in_place \
            --min_id "$top_hit_id" --threads "$cores" --hits_table "${runid}_${marker}_${ampsize}bp_TopHits_vsearch.tsv" \
            || echo "WARNING: --top_hit failed for ${dirname}; its results are complete but have no Top Hit columns." >&2
    fi

    #### Tidy up directory and move back to main working directory
    mkdir "1-Results and Report"
    mkdir "2-TSV Versions of Results"
    mkdir "3-Negative Control OTUs"
    mv *.xlsx *.html "1-Results and Report"
    mv Metabarcoding_Results*.tsv "2-TSV Versions of Results"
    mv *NegativeControlOTUs.tsv "3-Negative Control OTUs"
    cd $working_dir
    mv $marker_dir ./output/
done

#~#~#~#~#~#~#~#~#~#~#~#~#~#~##~#~#~#
#~#~#~#~ END MARKER FOR LOOP #~#~#~#
#~#~#~#~#~~#~#~#~#~#~#~#~#~#~#~#~#~#

##################### EXECUTE PIPELINE: FINISH ##########################
#########################################################################

END_TIME=$(date +%s)
end_human=$(date "+%Y-%m-%d %H:%M:%S")
ELAPSED=$(( END_TIME - START_TIME ))
# Format elapsed time as HH:MM:SS
HOURS=$(( ELAPSED / 3600 ))
MINUTES=$(( (ELAPSED % 3600) / 60 ))
SECONDS=$(( ELAPSED % 60 ))

{
echo "==============================="
echo "Pipeline Complete"
echo "==============================="
echo "MAP version: ${map_version}"
echo "Machine   : $(hostname)"
echo "CPU Cores : $cores"
echo "Memory    : ${mem_budget}GB usable of ${mem_total}GB (${mem_to_leave}GB left free)"
echo "Run name:   ${runid}"
echo "Started:    ${start_human}"
echo "Finished:   ${end_human}"
echo "Total Time: $(printf '%02d:%02d:%02d' $HOURS $MINUTES $SECONDS)"
echo "==============================="
} >> ./output/pipeline.log
if [ ${#incomplete_markers[@]} -gt 0 ]; then
    {
    echo "Markers NOT completed (their folders are in output/ with an _INCOMPLETE suffix):"
    printf '  %s\n' "${incomplete_markers[@]}"
    echo "==============================="
    } | tee -a ./output/pipeline.log >&2
fi

[ -n "$update_msg" ] && echo "NOTE: $update_msg" | tee -a ./output/pipeline.log

mv Demultiplexing_Results_* Individual_Raw_Fastq_Files* *_readcounts.txt metadata* mapping* runinfo.txt name_map.tsv ./output/
if [ -f "rc_primers_${runid}.txt" ]; then
    mv "rc_primers_${runid}.txt" ./output/
fi


#### Exit non-zero if any marker stopped at a failed step, so scripts that call MAP notice
[ ${#incomplete_markers[@]} -eq 0 ] || exit 1
