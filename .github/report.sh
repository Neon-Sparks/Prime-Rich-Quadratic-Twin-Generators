#!/bin/bash
# Runs a command and, if it fails, repeats the telling lines of its output as an error note of the workflow run.
# GitHub shows a run's notes to everyone, while its full logs need a login; the note makes a failure readable.
#   bash .github/report.sh cargo test -p kt-core
log=$(mktemp)
"$@" 2>&1 | tee "$log"
code=${PIPESTATUS[0]}
if [ "$code" -ne 0 ]; then
  msg=$( { grep -E "^test .* FAILED|panicked at|^error|^failures:|assertion|not found|No such file" "$log" | head -n 20
           echo "--- last lines ---"
           tail -n 15 "$log"; } | cut -c1-220 )
  msg="${msg//'%'/%25}"
  msg="${msg//$'\r'/}"
  msg="${msg//$'\n'/%0A}"
  echo "::error title=failed: $*::$msg"
fi
exit "$code"
