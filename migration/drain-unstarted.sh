#!/usr/bin/env bash
# Run locally from an authenticated operator environment. Dry run unless --apply.
# Cold GitHub API JSON is saved as provenance; HBP is the hot-path ledger.
set -euo pipefail
case "${1:-}" in
  "") mode=plan ;;
  --apply) mode=apply ;;
  *) echo "usage: bash migration/drain-unstarted.sh [--apply]" >&2; exit 2 ;;
esac
root="$(cd "$(dirname "$0")/.." && pwd)"
manifest="$root/migration/queued-runs-20261214.tsv"
archive="${GITRAM_ARCHIVE_DIR:-$HOME/gitram3-drain-20261214}"
umask 077
mkdir -p "$archive"
command -v gh >/dev/null
command -v jq >/dev/null
gh auth status >/dev/null
eligible=0; requests=0; held=0
check() {
  local repo="$1" id="$2" sha="$3" branch="$4" event="$5" path="$6" attempt="$7" dir="$8"
  gh api "repos/$repo/actions/runs/$id" > "$dir/run.json" || return 1
  jq -e --arg sha "$sha" --arg branch "$branch" --arg event "$event" --arg path "$path" --arg attempt "$attempt" '
    .status == "queued" and .head_sha == $sha and .head_branch == $branch and .event == $event and .path == $path and (.run_attempt|tostring) == $attempt and .run_attempt == 1
  ' "$dir/run.json" >/dev/null || return 1
  gh api "repos/$repo/actions/runs/$id/jobs?filter=all&per_page=100" > "$dir/jobs.json" || return 1
  jq -e '.total_count == (.jobs|length) and all(.jobs[]; (.status=="queued" or .status=="requested" or .status=="waiting" or .status=="pending") and .started_at==null)' "$dir/jobs.json" >/dev/null || return 1
  gh api "repos/$repo/actions/runs/$id/artifacts?per_page=100" > "$dir/artifacts.json" || return 1
  jq -e '.total_count == 0' "$dir/artifacts.json" >/dev/null || return 1
  gh api "repos/$repo/commits/$sha" --jq .sha > "$dir/source.sha" || return 1
  [[ "$(cat "$dir/source.sha")" == "$sha" ]] || return 1
  # PR target executes base workflow: save the run metadata and head workflow if present;
  # never infer that head workflow is the actual base/merge execution.
  local file="${path%%@*}"
  [[ "$file" == .github/workflows/* ]] || return 1
  gh api "repos/$repo/contents/$file?ref=$sha" --jq .content | base64 -d > "$dir/workflow-at-head.yml" || return 1
  [[ -s "$dir/workflow-at-head.yml" ]] || return 1
  (cd "$dir" && sha256sum run.json jobs.json artifacts.json source.sha workflow-at-head.yml > SHA256SUMS) || return 1
}
while IFS=$'\t' read -r repo id sha branch event path attempt policy name; do
  [[ "$repo" == \#* || -z "$repo" ]] && continue
  [[ "$policy" == REVIEW_UNSTARTED ]] || continue
  dir="$archive/${repo##*/}/$id"
  mkdir -p "$dir"
  if ! check "$repo" "$id" "$sha" "$branch" "$event" "$path" "$attempt" "$dir"; then
    printf 'GR3_DRAIN|repo=%s|run=%s|decision=PRESERVE|json=0\n' "$repo" "$id"
    held=$((held+1)); continue
  fi
  eligible=$((eligible+1))
  printf 'GR3_DRAIN|repo=%s|run=%s|decision=ELIGIBLE|json=0\n' "$repo" "$id"
  if [[ "$mode" == apply ]]; then
    # No atomic status-conditional cancel endpoint: there remains a small race.
    # Recheck immediately before issuing a normal cancel, never force-cancel.
    if check "$repo" "$id" "$sha" "$branch" "$event" "$path" "$attempt" "$dir" &&
       gh api -X POST "repos/$repo/actions/runs/$id/cancel" >/dev/null; then
      requests=$((requests+1))
      printf 'GR3_DRAIN|repo=%s|run=%s|decision=CANCEL_REQUEST_ACCEPTED|json=0\n' "$repo" "$id"
    else
      held=$((held+1))
      printf 'GR3_DRAIN|repo=%s|run=%s|decision=PRESERVE|json=0\n' "$repo" "$id"
    fi
  fi
done < "$manifest"
printf 'GR3_DRAIN_SUMMARY|mode=%s|eligible=%s|requests=%s|preserved=%s|json=0\n' "$mode" "$eligible" "$requests" "$held"
