#!/bin/bash

# Default number of concurrent queues (i.e., maximum simultaneous running queues)
queueN=100

# Parse command-line options
usage() {
    echo "Usage: $0 [-q queue_number] job_scripts..."
    echo "Example: $0 -q 50 *.sh"
    exit 1
}

while getopts ":q:" opt; do
  case $opt in
    q)
      if [[ $OPTARG =~ ^[0-9]+$ ]] && [[ $OPTARG -gt 0 ]]; then
        queueN=$OPTARG
      else
        echo "Error: -q requires a positive integer" >&2
        usage
      fi
      ;;
    \?)
      echo "Invalid option: -$OPTARG" >&2
      usage
      ;;
    :)
      echo "Option -$OPTARG requires an argument" >&2
      usage
      ;;
  esac
done

shift $((OPTIND - 1))

# Validate job script arguments
if [[ $# -eq 0 ]]; then
  echo "Error: No job scripts specified"
  usage
fi

# Get job script list
JOBS=("$@")
TOTAL_JOBS=${#JOBS[@]}
CONCURRENT_JOBS=$(( (TOTAL_JOBS + queueN - 1 ) / queueN ))

echo "Job Summary:"
echo "-------------------------"
echo "Total jobs:     $TOTAL_JOBS"
echo "Concurrent queues:   $queueN"
echo "Jobs per queue: $CONCURRENT_JOBS"
echo "-------------------------"
echo

# Main job submission loop
JOB_ID=""
declare -A QUEUE_TRACKER  # Track last job ID in each queue

for ((i=0; i<TOTAL_JOBS; i++)); do
  JOB=${JOBS[$i]}
  queue_index=$((i / CONCURRENT_JOBS))
  
  # Get last job ID in current queue
  last_job_in_queue=${QUEUE_TRACKER[$queue_index]}
  
  if [[ -z $last_job_in_queue ]]; then
    # First job in new queue
    JOB_ID=$(sbatch --parsable "$JOB")
    QUEUE_TRACKER[$queue_index]=$JOB_ID
  else
    # Subsequent jobs in queue depend on previous
    JOB_ID=$(sbatch --dependency=afterany:$last_job_in_queue --parsable "$JOB")
    QUEUE_TRACKER[$queue_index]=$JOB_ID
  fi
  
  # Display progress
  printf "Submitted: %4d/%d [Queue %3d] %s\n" \
    $((i+1)) $TOTAL_JOBS $((queue_index+1)) "$(basename "$JOB")"
done

echo "All jobs submitted successfully!"
