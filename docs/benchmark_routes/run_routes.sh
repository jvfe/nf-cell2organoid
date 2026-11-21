#!/bin/bash
# sc2 login node: submit the head jobs of the three full runs.
#   end:     baseline (scripts 00-09 without spatial weights) + route 2 (spatial mapping after phuEGO)
#   in_loop: route 1 (B+D spatial weights inside script 00, so in the seeds)
#   both:    route 1 plus the route 2 mapping of its networks
# The pipeline copy comes from deploy_sc2.sh (~/scratch/nf-cell2organoid). Container images go to
# scratch: conf/npad.config points singularity.cacheDir at $HOME, which is kept for results.
set -euo pipefail
cd ~/scratch/c2s_routes
cache_dir=/mnt/beegfs/scratch/jvfcavalcante/NXF_SINGULARITY_CACHEDIR
echo "singularity.cacheDir = '$cache_dir'" > scratch_cache.config
for mode in ${@:-end in_loop both}; do
  mkdir -p run_$mode
  sbatch -J c2s_$mode -p amd-512 -c 2 --mem=8G -t 48:00:00 -o run_$mode/head_%j.log --wrap "module load compilers/java/23.0.1; export NXF_VER=26.10.3 NXF_OPTS='-Xms512m -Xmx4g' NXF_SINGULARITY_CACHEDIR=$cache_dir NXF_OFFLINE=true; cd \$HOME/scratch/c2s_routes/run_$mode && \$HOME/.local/bin/nextflow run \$HOME/scratch/nf-cell2organoid -profile npad,singularity -c \$HOME/scratch/c2s_routes/scratch_cache.config -params-file \$HOME/scratch/c2s_routes/params_common.yaml --spatial_mode $mode --outdir results -work-dir \$HOME/scratch/c2s_routes/work_$mode -resume"
done
