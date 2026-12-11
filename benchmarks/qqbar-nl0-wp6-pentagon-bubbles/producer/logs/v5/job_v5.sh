# usage (cwd wp6/src): bash ../logs/v5/job_v5.sh TAG CMD...   detached-friendly; PID file + rusage log in logs/v5 (copy of logs/jobs/job.sh, v5 paths)
tag=$1; shift
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo $$ > ../logs/v5/$tag.pid
taskset -c 204,206,207,211 /run/current-system/sw/bin/time -f "cpu_user_s %U cpu_sys_s %S wall_s %e maxrss_kb %M" "$@" > ../logs/v5/$tag.log 2>&1
echo "exit $?" >> ../logs/v5/$tag.log
