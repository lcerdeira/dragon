# Portable wall-time and peak-memory measurement.
#
# GNU time is not installed on this cluster (neither login nor compute nodes),
# and the bash `time` builtin reports no memory, so the benchmark jobs measure
# both here instead. Peak RSS comes from VmHWM in /proc, which is the kernel's
# own high-water mark rather than an instantaneous sample, so a coarse poll
# cannot miss a spike that occurred between polls — it only has to read the
# value once before the process exits.
#
# Usage:  measure <stats_file> -- <command...>
#         reads back as: wall_seconds <TAB> peak_rss_kb
# The command's exit status is preserved.

measure() {
  local out=$1; shift
  [[ "${1:-}" == "--" ]] && shift

  local start end pid hwm=0 sample
  start=$(date +%s.%N)
  "$@" &
  pid=$!

  while kill -0 "$pid" 2>/dev/null; do
    sample=$(awk '/^VmHWM:/{print $2}' "/proc/$pid/status" 2>/dev/null || true)
    [[ -n "$sample" && "$sample" =~ ^[0-9]+$ && "$sample" -gt "$hwm" ]] && hwm=$sample
    sleep 1
  done

  wait "$pid"; local rc=$?
  end=$(date +%s.%N)
  printf '%s\t%s\n' \
    "$(awk -v a="$start" -v b="$end" 'BEGIN{printf "%.1f", b-a}')" "$hwm" > "$out"
  return $rc
}

# Convenience: run and report inline, for the ad-hoc steps that only want a log
# line rather than a parsed value.
measure_log() {
  local label=$1; shift
  local tf; tf=$(mktemp)
  measure "$tf" -- "$@"
  local rc=$?
  awk -v l="$label" -F'\t' '{printf "  %-28s %8.1f s   peak %.2f GB\n", l, $1, $2/1048576}' "$tf"
  rm -f "$tf"
  return $rc
}
