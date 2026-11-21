#!/bin/bash
# sc2 login node: submit the head jobs of the three full runs.
#   end:     baseline (scripts 00-09 without spatial weights) + route 2 (spatial mapping after phuEGO)
#   in_loop: route 1 (B+D spatial weights inside script 00, so in the seeds)
#   both:    route 1 plus the route 2 mapping of its networks
# The pipeline copy comes from deploy_sc2.sh (~/scratch/nf-cell2organoid). Container images go to
# scratch: conf/npad.config points singularity.cacheDir at $HOME, which is kept for results.
# The preempt QOS runs at most 10 jobs per user (100 submitted), shared with other projects, so each
# run queues at most 5 tasks and retries a refused submission; the head job resumes a failed run up
# to twice more. Submit one or two modes at a time (e.g. `run_routes.sh end`), not all at once.
set -euo pipefail
cd ~/scratch/c2s_routes
cache_dir=/mnt/beegfs/scratch/jvfcavalcante/NXF_SINGULARITY_CACHEDIR
cat > run.config <<EOF
singularity.cacheDir = '$cache_dir'
executor {
    \$slurm { queueSize = 5 }
    retry.reason      = 'Socket timed out|QOSMaxSubmitJobPerUserLimit'
    retry.maxAttempts = 30
    retry.delay       = '1min'
    retry.maxDelay    = '10min'
}
EOF
for mode in ${@:-end in_loop both}; do
  mkdir -p run_$mode
  sbatch -J c2s_$mode -p amd-512 -c 2 --mem=8G -t 48:00:00 -o run_$mode/head_%j.log --wrap "module load compilers/java/23.0.1; export NXF_VER=26.10.3 NXF_OPTS='-Xms512m -Xmx4g' NXF_SINGULARITY_CACHEDIR=$cache_dir NXF_OFFLINE=true; cd \$HOME/scratch/c2s_routes/run_$mode && for attempt in 1 2 3; do \$HOME/.local/bin/nextflow run \$HOME/scratch/nf-cell2organoid -profile npad,singularity -c \$HOME/scratch/c2s_routes/run.config -params-file \$HOME/scratch/c2s_routes/params_common.yaml --spatial_mode $mode --outdir results -work-dir \$HOME/scratch/c2s_routes/work_$mode -resume && break; done"
done
