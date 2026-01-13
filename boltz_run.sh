# activate conda environment
eval "$(conda shell.bash hook)"
conda activate "/mnt/public/wilsonmak/envs/boltz_pipeline"
SCRIPT_DIR="/mnt/public/wilsonmak/projects/boltz/"

OUTPUT_CSV_ONLY="false"
TOP_N=""

while getopts "f:on:" opt; do
  case $opt in
    f) FILEPATH="$OPTARG"
    ;;
    o) OUTPUT_CSV_ONLY=true
    ;;
    n) TOP_N="--top-n $OPTARG"
    ;;
    \?) echo "Invalid option -$OPTARG" >&2
    ;;
  esac
done

# Build command
CMD="python ${SCRIPT_DIR}/run_affinity.py $FILEPATH"
if [[ $OUTPUT_CSV_ONLY == true ]]; then
    CMD="$CMD -o"
fi
if [[ -n "$TOP_N" ]]; then
    CMD="$CMD $TOP_N"
fi

eval $CMD  
