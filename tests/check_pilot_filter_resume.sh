#!/usr/bin/env bash
# Turning filter_non_conversion on must re-align the pilot under -resume, not reuse
# unfiltered alignments: its value once reached PILOT_ALIGN only through flag() inside
# the script, which Nextflow's cache key misses (klone, 2026-12-20). Run from the
# repository root after `nextflow run workflows/pilot -profile test -stub`.
set -euo pipefail
nextflow run workflows/pilot -profile test -stub -resume --filter_non_conversion true
log=.nextflow.log
cached_subsample=$(grep -c 'Cached process > PILOT_SUBSAMPLE' "$log" || true)
cached_align=$(grep -c 'Cached process > PILOT_ALIGN' "$log" || true)
if [ "$cached_subsample" -eq 0 ]; then
    echo "check_pilot_filter_resume: -resume reused nothing, so the check proves nothing" >&2; exit 1
fi
if [ "$cached_align" -ne 0 ]; then
    echo "check_pilot_filter_resume: $cached_align PILOT_ALIGN task(s) reused with the filter turned on" >&2; exit 1
fi
grep -q '"non_conversion_filter": "--threshold 3"' results/test/TEST2026_FIXTURE_WGBS/pilot/TEST/pilot.json
echo "check_pilot_filter_resume: OK ($cached_subsample subsample task(s) reused, every PILOT_ALIGN re-run)"
