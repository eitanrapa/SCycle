#!/usr/bin/env bash
# Tests of planar3d, about a minute on three cores: planar3d/run_tests.sh [work directory]     PYTHON=... (numpy); exit 1 if one fails
#   1 the dislocation solution (six conditions that make it unique), 2 the fast stress operators against direct sums, 3 the 2D limit against an independent program
#   for three sets of laws, 4 the SCEC benchmark BP5-QD against the published results, 5 a run stopped and started again against one that was not
set -u
here=$(cd "$(dirname "$0")" && pwd); work=${1:-$(mktemp -d)}; py=${PYTHON:-$HOME/venvs/scycle/bin/python}; export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1; bad=0
make -s -C "$here" tests || exit 1; b=$here/bin; mkdir -p "$work"; rm -rf "$work"/{null,fab10,k5,bp5,whole,parts}
gen() { "$py" "$here/make_input.py" "$@" > /dev/null || exit 1; }
for l in null fab10 k5; do gen two --two-d --dx 0.2 --Dc 0.02 --years 1200 --law $l --out "$work/$l"; done
gen bp5 --years 1000 --out "$work/bp5"; gen two --length 40 --dx 0.8 --Dc 0.08 --law k5 --angle 15 --years 60 --out "$work/whole"; gen two --length 40 --dx 0.8 --Dc 0.08 --law k5 --angle 15 --years 60 --out "$work/parts" --set maxSteps=700
(for l in null fab10 k5; do "$b/planar3d" "$work/$l/run.in" > "$work/$l.log"; done; "$b/test_okada" > "$work/okada.log") &
(for l in null fab10 k5; do "$b/test_2d" "$work/$l" > "$work/$l.ref"; done) &
("$b/planar3d" "$work/bp5/run.in" > "$work/bp5.log") &
("$b/planar3d" "$work/whole/run.in" > "$work/whole.log"; "$b/planar3d" "$work/parts/run.in" > "$work/parts.log"; sed -i.bak -e 's/^maxSteps.*//' "$work/parts/run.in"; "$b/planar3d" "$work/parts/run.in" >> "$work/parts.log"; "$b/test_elastic" > "$work/elastic.log") &
wait
for t in okada elastic; do tail -1 "$work/$t.log" | grep -q "all checks passed" && echo "ok      $t" || { echo "FAILED  $t"; bad=1; }; done
"$py" - "$work" <<'PY' || bad=1
import csv, sys
w = sys.argv[1]; bad = 0
def rd(p): return list(csv.DictReader(open(p)))
def say(ok, what):
    global bad; bad |= not ok; print(('ok      ' if ok else 'FAILED  ') + what)
for l in ('null', 'fab10', 'k5'):
    a, b = rd('%s/%s/events.csv' % (w, l)), rd('%s/%s/events_2d.csv' % (w, l)); same = [x['fault'] for x in a] == [x['fault'] for x in b] and len(a) > 3
    dt = max(abs(float(x['onset_yr']) - float(y['onset_yr'])) for x, y in zip(a, b)); dp = max(abs(float(x['moment_Nm'])/30e9/1e8/float(y['potency_m2']) - 1) for x, y in zip(a, b))
    say(same and dt < .5 and dp < .005, '2D limit, %s: %d earthquakes %s, onsets within %.2f yr, potency within %.2f %%' % (l, len(a), ''.join(x['fault'] for x in a), dt, 100*dp))
e = rd(w + '/bp5/events.csv'); t = [float(x['onset_yr']) for x in e]; r = [y - x for x, y in zip(t, t[1:])]; d = float(e[2]['duration_s']); s = float(e[2]['dtau_MPa'])
say(len(r) > 2 and all(230 < x < 250 for x in r) and 33 < d < 46 and 5 < s < 6, 'BP5-QD: an earthquake every %.1f-%.1f yr (published 230-250), %.0f s (33-43), stress drop %.1f MPa (5.3-5.5)' % (min(r), max(r), d, s))
f = lambda n: open(w + '/' + n + '/checkpoint.bin', 'rb').read(); say(f('whole') == f('parts'), 'stopped after 700 steps and started again: the final state is %s' % ('bit-identical' if f('whole') == f('parts') else 'DIFFERENT'))
sys.exit(bad)
PY
[ $bad = 0 ] && echo "all tests passed ($work)" || echo "TESTS FAILED ($work)"; exit $bad
