#!/usr/bin/env bash
# Annotate cortical clusters on Hazel. Pass a fixed checkout and check or full CHECK_JOB.
# Inspect the check job's maps before submitting full with the same revision.
#SBATCH --job-name=nmd_atlas
#SBATCH --account=statmind_cpu
#SBATCH --partition=compute
#SBATCH --qos=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/rs1/researchers/a/afmejia/Projects/brain_stimulation_utah/20261025_BayesfMRI_AreaFiltering/logs/atlas-%j.out
#SBATCH --error=/rs1/researchers/a/afmejia/Projects/brain_stimulation_utah/20261025_BayesfMRI_AreaFiltering/logs/atlas-%j.err
set -euo pipefail
checkout=$(realpath "$1")
cd "$checkout"
commit=$(git get-tar-commit-id < code.tar)
for script in 20260313_BayesfMRI2/scripts/07_group_level_atlas_annotation.{R,slurm}; do
  tar -xOf code.tar "$script" | cmp - "$script"
done
export NMD_PHASE=$2
export NMD_CHECK_JOB=${3:-}
source /rs1/researchers/a/afmejia/Software/ywu226/envs/nmd-bayesfmri-0.15.0-20261025/activate.sh
run=/rs1/researchers/a/afmejia/Projects/brain_stimulation_utah/20261025_BayesfMRI_AreaFiltering/full/group_area_20_30_40
record="$run/analysis_records/atlas_annotation"
job="$record/job-$SLURM_JOB_ID"
export TMPDIR="/share/statmind/ywu226/nmd-atlas/job-$SLURM_JOB_ID"
mkdir -p "$job" "$TMPDIR"
exec 9>"$record/annotation.lock"
flock -n 9
cd "$job"
echo "$commit" > code_commit.txt
cp "$checkout/code.tar" .
scontrol show job "$SLURM_JOB_ID" > slurm_job.txt
wb_command -version > workbench.txt
if [[ $NMD_PHASE == full ]]; then
  [[ $NMD_CHECK_JOB =~ ^[0-9]+$ ]]
  review="$record/job-$NMD_CHECK_JOB"
  cmp code_commit.txt "$review/code_commit.txt"
  (cd "$review" && sha256sum -c review.sha256)
else
  [[ $NMD_PHASE == check ]]
fi
bash "$NMD_ENV_ROOT/run_headless_R.sh" "$checkout/20260313_BayesfMRI2/scripts/07_group_level_atlas_annotation.R" | tee annotation_checks.txt
if [[ $NMD_PHASE == check ]]; then
  sha256sum *.gii *.png *.rds *.csv > review.sha256
else
  sha256sum cluster_*destrieux.csv > tables.sha256
fi
