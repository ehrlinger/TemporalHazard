#!/bin/bash
# Run a fractional-weight SAS capture: the AVC job (default) or the
# repeated-events job (#804).
#
# Usage:  cd to this directory, then ./run.sh [avc-weighted|repeat-weighted]
#
# Set HAZAPPS and HZ_MACROS before calling if the auto-discovery below does
# not find the CCF HAZARD install (HZ_MACROS is used instead of MACROS to
# avoid clobbering an ambient $MACROS pointing at the general SAS library):
#   HAZAPPS=/path/to/hazard/bin  HZ_MACROS=/path/to/hazard/macros  ./run.sh

set -euo pipefail

# Which job: avc-weighted (default) or repeat-weighted (#804).
JOB="${1:-avc-weighted}"
if [ "$JOB" = "avc-weighted" ]; then META=weighted_meta.txt; else META="${JOB}_meta.txt"; fi
[ -f "$JOB.sas" ] || { echo "ERROR: no $JOB.sas in this folder."; exit 1; }

DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR"

# ---------------------------------------------------------------------------
# Discover HAZAPPS (directory containing hazard.exe / hazard)
# $HAZARD is the CCF-standard env var name on lri-sas-p-* servers
# Prefer ~/hazard/bin (local build) over the system install
# ---------------------------------------------------------------------------
if [ -z "${HAZAPPS:-}" ]; then
  for d in \
      "$HOME/hazard/bin" \
      "${HAZARD:-}" \
      /programs/apps/sas/hazard \
      /opt/hazard/bin \
      /opt/hazard \
      "$HOME/hazard"; do
    [ -z "$d" ] && continue
    if [ -f "$d/hazard.exe" ] || [ -f "$d/hazard" ]; then
      HAZAPPS="$d"
      break
    fi
  done
fi

if [ -z "${HAZAPPS:-}" ]; then
  echo "ERROR: Cannot find the HAZARD binary."
  echo "  Set HAZAPPS=/path/to/dir/containing/hazard.exe before running."
  exit 1
fi
# The %HAZARD macro runs $HAZAPPS/hazard.exe on every platform, but a Linux
# build of ehrlinger/hazard is named plain `hazard`.
if [ ! -f "$HAZAPPS/hazard.exe" ]; then
  echo "ERROR: $HAZAPPS has no hazard.exe, which the %HAZARD macro calls."
  echo "  For a source build: cp $HAZAPPS/hazard $HAZAPPS/hazard.exe"
  exit 1
fi
export HAZAPPS

# ---------------------------------------------------------------------------
# Discover MACROS (directory containing hazard.sas for SASAUTOS)
# Always verify -- the ambient $MACROS env var may point to the general
# SAS macro library, not the HAZARD-specific macros.
# ---------------------------------------------------------------------------
# Honor a caller-supplied HZ_MACROS first; otherwise auto-discover.
_hz_macros=""
for d in \
    "${HZ_MACROS:-}" \
    "$HAZAPPS" \
    "$HAZAPPS/macros" \
    "$(cd "$HAZAPPS/.." 2>/dev/null && pwd)/macros" \
    /programs/apps/sas/hazard \
    /opt/hazard/macros \
    "$HOME/hazard/macros"; do
  [ -z "$d" ] && continue
  if [ -f "$d/hazard.sas" ]; then
    _hz_macros="$(cd "$d" && pwd)"
    break
  fi
done

if [ -z "$_hz_macros" ]; then
  echo "ERROR: Cannot find hazard.sas (SASAUTOS macros directory)."
  echo "  Looked in: $HAZAPPS, $HAZAPPS/macros, and common paths."
  echo "  Set HZ_MACROS=/path/to/dir/containing/hazard.sas before running."
  exit 1
fi
export HZ_MACROS="$_hz_macros"   # use HZ_MACROS to avoid clobbering ambient $MACROS

echo "HAZAPPS=$HAZAPPS"
echo "HZ_MACROS=$HZ_MACROS"
echo ""

mkdir -p capture
# Clear the last run's output, so a failed run cannot leave an old listing
# or meta in capture/ to be read as this run's result.
rm -f "$JOB.lst" "$JOB.log" "capture/$JOB.lst" "capture/$META"

# SAS Foundation overrides $TMPDIR internally to /saswork/, breaking the
# XPORT handoff to the C binary.  Pass HZ_TMPDIR so the SAS script can call
# OPTIONS SET=TMPDIR before %HAZARD runs.  Use $HOME/tmp (short path) because
# the HAZARD C binary likely has a fixed-size path buffer (~64-80 chars).
mkdir -p "$HOME/tmp"
export HZ_TMPDIR="$HOME/tmp"

echo "Running SAS..."
# Run SAS; capture exit code without letting set -e abort before we report
sas_rc=0
# The site SAS config sets HAZAPPS at startup and wins over the shell's, so an
# exported HAZAPPS never reaches the %HAZARD macro (#803). An option on the
# command line overrides the config.
sas -set HAZAPPS "$HAZAPPS" "$JOB.sas" || sas_rc=$?

if [ $sas_rc -ne 0 ]; then
  echo "WARNING: SAS exited with code $sas_rc -- check $JOB.log for errors."
fi

# Which HAZARD build ran. It is printed to the log, not the listing, and two
# builds fit different WEIGHT likelihoods (#803), so it goes in the meta.
if [ -f "$JOB.log" ] && [ -f "capture/$META" ]; then
  # No match when SAS failed before HAZARD ran: that must not stop the script
  # under `set -e` before it prints the log below.
  hz_ver=$(grep -o 'C-Version [0-9.]*' "$JOB.log" | head -1 | sed 's/C-Version //' || true)
  echo "hazard_c_version=${hz_ver:-unknown}" >> "capture/$META"
  echo "HAZARD C-Version: ${hz_ver:-unknown}"
fi

# Copy the SAS listing to capture/ -- this is the raw output parsed by R
if [ -f "$JOB.lst" ]; then
  cp "$JOB.lst" capture/
  echo "Listing captured: capture/$JOB.lst"
else
  echo "WARNING: $JOB.lst not found -- SAS may not have run."
fi

# Always show last few lines of the log so errors are visible
if [ -f "$JOB.log" ]; then
  echo ""
  echo "--- last 20 lines of $JOB.log ---"
  tail -20 "$JOB.log"
fi

echo ""
echo "Files in capture/:"
ls -lh capture/ 2>/dev/null || echo "(empty)"

# A run with no listing, or with no HAZARD version in its log, is not a
# capture. A non-zero SAS code alone is not: SAS returns 1 for warnings.
if [ ! -f capture/"$JOB.lst" ] || [ "${hz_ver:-unknown}" = "unknown" ]; then
  echo "CAPTURE FAILED: do not build a fixture from this run."
  exit 1
fi
