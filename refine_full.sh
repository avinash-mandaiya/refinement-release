#!/bin/bash
#$ -N rf4_run_job
#$ -q all.q
#$ -cwd
#$ -pe sge_pe 64
#$ -l mem_free=1G
#$ -l h_rt=24:00:00            # Set job runtime limit 
#$ -o /nfs/user/am2957/assemble-release/logs/output.log  # Standard output file
#$ -e /nfs/user/am2957/assemble-release/logs/error.log   # Standard error file

export OMP_NUM_THREADS=64

make -f refine_full.mk run


