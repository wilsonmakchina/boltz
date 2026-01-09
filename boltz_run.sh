# activate conda environment
eval "$(conda shell.bash hook)"
conda activate "/mnt/public/wilsonmak/envs/boltz_pipeline"
SCRIPT_DIR="/mnt/public/wilsonmak/projects/boltz/"

OUTPUT_CSV_ONLY="false"

while getopts "f:o" opt; do
  case $opt in
    f) FILEPATH="$OPTARG"
    ;;
    o) OUTPUT_CSV_ONLY=true
    ;;
    \?) echo "Invalid option -$OPTARG" >&2
    ;;
  esac
done

if [[ $OUTPUT_CSV_ONLY == true ]]; then
    python "${SCRIPT_DIR}/run_affinity.py" $FILEPATH -o
else
    python "${SCRIPT_DIR}/run_affinity.py"  $FILEPATH
fi  
