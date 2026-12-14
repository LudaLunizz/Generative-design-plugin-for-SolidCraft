#!/usr/bin/env bash
# End-to-end test against the installed SolidCraft (solidcraft-cli, headless, no window).
# Runs every library material through the real card validator, applies materials, reads the
# report, checks undo, and reopens the saved design with no plugin involved.
# Usage: tests/cli-test.sh   (after cargo xtask build)
set -euo pipefail
cd "$(dirname "$0")/.."
root=$(pwd)
pkg=$root/target/package/gen-design-engine
[ -f "$pkg/plugin.wasm" ] || { echo "run cargo xtask build first" >&2; exit 1; }
work=$(mktemp -d /tmp/gde-cli-test.XXXXXX)
trap '[ "${KEEP:-}" ] || rm -rf "$work"' EXIT
cp -r "$pkg" "$work/gen-design-engine"
cd "$work"
fail() { echo "FAIL: $*" >&2; exit 1; }

# 1. Inspect (no code runs) and take the approval hash.
echo '[{"command":"plugin.inspect","params":{"path":"gen-design-engine"}}]' > inspect.json
solidcraft-cli run inspect.json --results --json-out inspect.out --quiet
approval=$(jq -r '.[0].approval' inspect.out)
[ "$(jq -r '.[0].within_host_limits' inspect.out)" = true ] || fail "package is over the host limits: $(jq -c '.[0].limits_error' inspect.out)"
[ ${#approval} -ge 32 ] || fail "no approval hash: $(cat inspect.out)"
echo "inspect ok, approval ${approval:0:16}..."

run_step() { # entry params-json
  jq -nc --arg a "$approval" --arg e "$1" --argjson p "$2" '{command:"plugin.run",params:{path:"gen-design-engine",approval:$a,entry:$e,params:$p}}'
}

# 2. Every library material must pass SolidCraft's own card check (material.create).
ids=$(jq -r '.runtime.entries[] | select(.name=="apply-material") | .input_schema.properties.material.oneOf[].const' gen-design-engine/plugin.json)
{
  echo '['
  i=0
  for id in $ids; do
    echo "{\"command\":\"solid.box\",\"params\":{\"length\":10,\"width\":10,\"height\":10,\"body_name\":\"B_$i\"}},"
    run_step apply-material "{\"material\":\"$id\",\"bodies\":[\"B_$i\"]}"; echo ','
    i=$((i+1))
  done
  run_step material-report '{"safety_factor":2}'; echo ','
  echo '{"command":"inspect.measure","params":{}}'
  echo ']'
} > all.json
solidcraft-cli run all.json --results --json-out all.out --save all.sc --quiet || fail "run failed: $(head -c 2000 all.out 2>/dev/null)"
n=$(echo "$ids" | wc -w)
created=$(jq '[.[] | (.result? // .) | select(type=="object" and .created==true)] | length' all.out)
[ "$created" = "$n" ] || fail "created $created of $n materials"
report=$(jq -c '[.[] | (.result? // .) | select(type=="object" and has("stress_analysis"))][0]' all.out)
[ "$(echo "$report" | jq '.bodies | map(select(.allowable_mpa != null)) | length')" = "$n" ] || fail "report misses strengths: $report"
echo "all $n library materials created and assigned; report has allowable stress for each"
echo "$report" | jq -r '.bodies[] | "  \(.body)  \(.material)  \(.mass_g) g  allowable \(.allowable_mpa) MPa (\(.allowable_basis))"'

# 3. Reapplying reuses the material; a one-step undo removes only the assignment.
{
  echo '['
  echo '{"command":"solid.box","params":{"length":10,"width":20,"height":5,"body_name":"Plate"}},'
  run_step apply-material '{"material":"steel-s235jr"}'; echo ','
  run_step apply-material '{"material":"steel-s235jr","bodies":["Plate"]}'; echo ','
  echo '{"command":"inspect.measure","params":{"bodies":["Plate"]}},'
  echo '{"command":"edit.undo","params":{}},'
  echo '{"command":"inspect.measure","params":{"bodies":["Plate"]}}'
  echo ']'
} > undo.json
solidcraft-cli run undo.json --results --json-out undo.out --quiet || fail "undo run failed: $(head -c 2000 undo.out 2>/dev/null)"
[ "$(jq -r '.[1].result.created' undo.out)" = true ] && [ "$(jq -r '.[2].result.created' undo.out)" = false ] || fail "second apply should reuse"
mass=$(jq -r '.[3].bodies[0].mass_g' undo.out)
python3 -I -c "import sys; sys.exit(0 if abs($mass - 7.85) < 1e-6 else 1)" || fail "steel plate mass $mass, expected 7.85 g"
[ "$(jq -r '.[5].bodies[0].material' undo.out)" = "Steel S235JR" ] || fail "undo of the reapply changed the material"
echo "reuse + undo ok (plate 7.85 g)"

# 4. Hostile input is refused and changes nothing.
{
  echo '['
  echo '{"command":"solid.box","params":{"length":1,"width":1,"height":1,"body_name":"X"}},'
  run_step apply-material '{"material":"unobtainium"}'
  echo ']'
} > bad.json
if solidcraft-cli run bad.json --results --json-out bad.out --quiet 2>bad.err; then fail "unknown material was accepted"; fi
grep -qs "not in the library" bad.err bad.out || fail "refusal does not say why: $(cat bad.err)"
echo "bad input refused: $(grep -hos 'not in the library[^;]*' bad.err bad.out | head -n 1)"

# 5. Stress check in the real app: a cantilever against beam theory, and a plate held by a hole.
{
  echo '['
  echo '{"command":"solid.box","params":{"length":100,"width":10,"height":5,"body_name":"Bar"}},'
  run_step apply-material '{"material":"aluminium-6061-t6","body":"Bar"}'; echo ','
  run_step stress-check '{"fixed":"-x","load":"+x","force_y":-100,"resolution":200,"picture":false}'
  echo ']'
} > stress.json
solidcraft-cli run stress.json --results --json-out stress.out --quiet || fail "stress run failed: $(head -c 2000 stress.out 2>/dev/null)"
p99=$(jq -r '.[2].result.p99_von_mises_mpa' stress.out); disp=$(jq -r '.[2].result.max_displacement_mm' stress.out)
peak=$(jq -r '.[2].result.max_von_mises_mpa' stress.out); singular=$(jq -r '.[2].result.singular_peak_mpa' stress.out)
python3 -I -c "import sys; sys.exit(0 if 100 <= $p99 <= 135 and 1.11 <= $disp <= 1.20 else 1)" \
  || fail "cantilever off beam theory (120 MPa, 1.17 mm): p99 $p99 MPa, tip $disp mm"
# the clamped corners are singular: the verdict's peak is extrapolated to them and must sit at beam theory
python3 -I -c "import sys; sys.exit(0 if 116 <= $peak <= 124 else 1)" \
  || fail "cantilever peak off beam theory (120 MPa): $peak MPa (singular corner value $singular)"
jq -e '.[2].result.peak_read.method == "extrapolated to the edge of a support"' stress.out >/dev/null || fail "peak not extrapolated: $(jq -c '.[2].result.peak_read' stress.out)"
# 5a. fatigue in the real app: S235JR, reversed: endurance 180 MPa (0.5 x 360), SF = 180 / peak
{
  echo '['
  echo '{"command":"solid.box","params":{"length":100,"width":10,"height":5,"body_name":"Bar"}},'
  run_step stress-check '{"fixed":"-x","load":"+x","force_y":-100,"resolution":120,"picture":false,"material":"steel-s235jr","cycling":"reversed"}'; echo ','
  run_step stress-check '{"fixed":"-x","load":"+x","force_y":-100,"resolution":120,"picture":false,"material":"petg-printed","cycling":"pulsating"}'
  echo ']'
} > fatigue.json
solidcraft-cli run fatigue.json --results --json-out fatigue.out --quiet || fail "fatigue run failed: $(head -c 2000 fatigue.out 2>/dev/null)"
jq -e '.[1].result | .fatigue.endurance_limit_mpa == 180 and ((.fatigue.safety_factor * .max_von_mises_mpa / 180) - 1 | fabs < 0.01)' fatigue.out >/dev/null \
  || fail "fatigue check off: $(jq -c '.[1].result.fatigue' fatigue.out)"
jq -e '.[2].result | .passes == false and (.verdict | contains("no fatigue data"))' fatigue.out >/dev/null \
  || fail "PETG with cycling should give no pass: $(jq -r '.[2].result.verdict' fatigue.out)"
echo "fatigue: $(jq -r '.[1].result.verdict' fatigue.out)"
echo "stress check: cantilever peak $peak MPa, p99 $p99 MPa (beam theory 120; singular corner $singular), tip $disp mm (1.17); $(jq -r '.[2].result.verdict' stress.out)"
{
  echo '['
  echo '{"command":"solid.box","params":{"length":100,"width":30,"height":5,"body_name":"Plate"}},'
  echo '{"command":"solid.hole","params":{"body":"Plate","position":[15,15,5],"diameter":6}},'
  run_step apply-material '{"material":"pla-printed","body":"Plate"}'; echo ','
  echo '{"command":"model.faces","params":{"body":"Plate"}}'
  echo ']'
} > hole1.json
solidcraft-cli run hole1.json --results --json-out hole1.out --quiet --save hole.sc || fail "hole setup failed"
bore=$(jq -r '[.[3].faces[] | select(.cylinder != null) | .name][0]' hole1.out)
{
  echo '['
  run_step stress-check "{\"fixed\":\"$bore\",\"load\":\"+x\",\"force_y\":-20,\"picture\":true}"
  echo ']'
} > hole2.json
solidcraft-cli run hole2.json --in hole.sc --results --json-out hole2.out --quiet || fail "hole stress run failed: $(head -c 2000 hole2.out 2>/dev/null)"
jq -e '.[0].result.solver.converged and .[0].result.supports.grid_nodes >= 8' hole2.out >/dev/null || fail "hole check: $(jq -c '.[0].result | {solver, supports}' hole2.out)"
echo "stress check: plate held by $bore: $(jq -r '.[0].result.verdict' hole2.out)"
jq -r '.[0].result.picture[]' hole2.out | sed 's/^/    |/'

# 5b. optimise-plate in the real app: sketch + extrude + material in one undo step, and the
# drawn solid matches the optimiser's own area.
{
  echo '['
  run_step optimise-plate '{"width_mm":120,"height_mm":60,"thickness_mm":8,"cells":40,"iterations":30}'; echo ','
  echo '{"command":"inspect.measure","params":{}},'
  echo '{"command":"edit.undo","params":{}},'
  echo '{"command":"document.inspect","params":{"bodies":"names","timeline":false}}'
  echo ']'
} > plate.json
solidcraft-cli run plate.json --results --json-out plate.out --quiet || fail "optimise-plate run failed: $(head -c 3000 plate.out 2>/dev/null)"
want=$(jq -r '.[0].result.design.volume_mm3' plate.out)
got=$(jq -r '.[1].bodies[0].volume_mm3' plate.out)
python3 -I -c "import sys; w,g=$want,$got; sys.exit(0 if abs(g-w)/w < 0.01 else 1)" || fail "plate volume $got mm3, optimiser says $want"
jq -e '.[1].bodies[0] | .bbox.min[0] >= -0.01 and .bbox.min[1] >= -0.01 and .bbox.max[0] <= 120.01 and .bbox.max[1] <= 60.01 and (.bbox.max[2] - .bbox.min[2]) > 7.99 and (.bbox.max[2] - .bbox.min[2]) < 8.01 and .material == "Aluminium 6061-T6"' plate.out >/dev/null || fail "plate bbox/material: $(jq -c '.[1].bodies[0]' plate.out)"
jq -e '(.[3].bodies // .[3]) | tostring | contains("Optimised plate") | not' plate.out >/dev/null || fail "undo left the plate behind: $(jq -c '.[3]' plate.out)"
# the strength estimate also reports the peak next to the point load (cantilever tip), with the cell size
jq -e '.[0].result.strength_estimate | (.cell_mm > 0) and (.near_points.peak_von_mises_mpa > 0) and (.near_points.passes | type == "boolean")' plate.out >/dev/null \
  || fail "optimise-plate strength estimate lacks near_points/cell_mm: $(jq -c '.[0].result.strength_estimate' plate.out)"
echo "optimise-plate: $(jq -r '.[0].result.design | "\(.outlines) outlines, \(.mass_g) g, share \(.volume_share_found)"' plate.out), solid $got mm3 = optimiser $want mm3; one undo removes it"

# 5b'. goal lightest and load cases in the real app: the lightest plate holds yield / 2 on its grid (the drawn
# part's estimate, within 10 %), with less material than the stiffness run above; the worst case of two
# mirrored loads gives both about the same deflection.
{
  echo '['
  run_step optimise-plate '{"width_mm":120,"height_mm":60,"thickness_mm":8,"force_n":1500,"cells":60,"iterations":70,"goal":"lightest","name":"Light"}'; echo ','
  run_step optimise-plate '{"load_case":"custom","width_mm":120,"height_mm":60,"thickness_mm":8,"setup":"fixed=left; load=120:60:0:-500 | 120:0:0:500","combine":"worst","cells":80,"iterations":40,"name":"Worst"}'
  echo ']'
} > light.json
solidcraft-cli run light.json --results --json-out light.out --quiet || fail "lightest / load-case run failed: $(head -c 3000 light.out 2>/dev/null)"
jq -e '.[0].result | .goal.goal == "lightest" and .strength_estimate.safety_factor >= 1.8 and .design.volume_share_found < 0.4' light.out >/dev/null \
  || fail "lightest plate off: $(jq -c '.[0].result | {goal, sf: .strength_estimate.safety_factor, share: .design.volume_share_found, warnings}' light.out)"
jq -e '.[1].result.load_cases | length == 2 and ((.[0].deflection_mm / .[1].deflection_mm) - 1 | fabs < 0.15)' light.out >/dev/null \
  || fail "worst case of two mirrored loads not balanced: $(jq -c '.[1].result.load_cases' light.out)"
echo "optimise-plate lightest: share $(jq -r '.[0].result.design.volume_share_found' light.out), SF $(jq -r '.[0].result.strength_estimate.safety_factor' light.out) (needed 2, cut $(jq -r '.[0].result.goal.density_cut' light.out)); worst case deflections $(jq -c '[.[1].result.load_cases[].deflection_mm]' light.out)"

# 5b2. The same plate with a build direction: drawn as the optimiser says, self-supporting on the
# grid (a few cells may remain after smoothing), and one undo removes it.
{
  echo '['
  run_step optimise-plate '{"width_mm":120,"height_mm":60,"thickness_mm":8,"cells":40,"iterations":40,"build_direction":"up"}'; echo ','
  echo '{"command":"inspect.measure","params":{}},'
  echo '{"command":"edit.undo","params":{}},'
  echo '{"command":"document.inspect","params":{"bodies":"names","timeline":false}}'
  echo ']'
} > plate-up.json
solidcraft-cli run plate-up.json --results --json-out plate-up.out --quiet || fail "optimise-plate (build up) run failed: $(head -c 3000 plate-up.out 2>/dev/null)"
want=$(jq -r '.[0].result.design.volume_mm3' plate-up.out)
got=$(jq -r '.[1].bodies[0].volume_mm3' plate-up.out)
python3 -I -c "import sys; w,g=$want,$got; sys.exit(0 if abs(g-w)/w < 0.01 else 1)" || fail "build-up plate volume $got mm3, optimiser says $want"
# Grey cells at the 0.5 cut can still hang after 40 iterations: up to 1.8 % of the drawn cells over 20 grid and
# iteration counts (6 here), against 9 % with no build direction, so the limit is a share, not a cell count.
# Drawn cells = area / (120 mm / 40 cells)^2.
jq -e '.[0].result | .overhang.build_direction == "up" and .overhang.limit_deg == 45 and .overhang.unsupported_cells <= 0.03 * .design.area_mm2 / 9' plate-up.out >/dev/null || fail "build-up plate still needs support: $(jq -c '.[0].result | {overhang, area_mm2: .design.area_mm2}' plate-up.out)"
jq -e '(.[3].bodies // .[3]) | tostring | contains("Optimised plate") | not' plate-up.out >/dev/null || fail "undo left the build-up plate behind"
echo "optimise-plate with build direction up: $(jq -r '.[0].result.overhang | "\(.unsupported_cells) cells need support"' plate-up.out), solid $got mm3 = optimiser $want mm3; one undo removes it"

# 5c. bar-bracket in the real app: a body of bars, joints, plate, pad and holes, every bar at SF 4 for
# strength and buckling, in one undo step. Pieces that would run past the 30 s plugin limit come back as
# separate bodies with a ready Combine; after it there is one closed body.
{
  echo '['
  run_step bar-bracket '{}'; echo ','
  echo '{"command":"document.inspect","params":{"bodies":"names","timeline":false}},'
  echo '{"command":"edit.undo","params":{}},'
  echo '{"command":"document.inspect","params":{"bodies":"names","timeline":false}},'
  echo '{"command":"edit.redo","params":{}}'
  echo ']'
} > bars.json
solidcraft-cli run bars.json --results --json-out bars.out --save bars.sc --quiet || fail "bar-bracket run failed: $(head -c 3000 bars.out 2>/dev/null)"
jq -e '.[0].result.summary | .lowest_sf_strength >= 3.99 and .lowest_sf_buckling >= 3.99' bars.out >/dev/null || fail "bar SF: $(jq -c '.[0].result.summary' bars.out)"
jq -e '(.[3].bodies // .[3]) | tostring | contains("Bar bracket") | not' bars.out >/dev/null || fail "undo left the bracket behind"
combine=$(jq -c '.[0].result.combine' bars.out)
if [ "$combine" != null ]; then
  jq -nc --argjson c "$combine" '[$c]' > combine.json
  solidcraft-cli run combine.json --in bars.sc --save bars.sc --results --json-out combine.out --quiet || fail "Combine of the bar-bracket parts failed: $(head -c 2000 combine.out)"
fi
echo '[{"command":"inspect.measure","params":{}}]' > barsm.json
solidcraft-cli run barsm.json --in bars.sc --results --json-out barsm.out --quiet
jq -e '.[0].bodies | length == 1 and .[0].closed and .[0].bbox.min[0] > -0.01 and .[0].bbox.max[0] < 150.01 and .[0].material == "PETG (3D printed, generic)"' barsm.out >/dev/null || fail "bar body: $(jq -c '.[0].bodies | map({name, closed, material})' barsm.out)"
echo "bar-bracket: $(jq -r '.[0].result.summary | "\(.bars) bars of \(.candidates), \(.joined) of \(.pieces) pieces joined in the call, SF \(.lowest_sf_strength) / \(.lowest_sf_buckling), tip \(.tip_moves_mm) mm"' bars.out); $([ "$combine" != null ] && echo "Combine joined the rest; ")one closed body; one undo removes it"

# 5d. SolidCraft's own test runner on the package's test cases (tests/*.json), every entry covered.
# Required: `plugin test` is in every SolidCraft the plugin supports (0.45 and newer). The old fallback
# (`solidcraft-cli | grep`) could never match under pipefail, so a missing runner skipped this stage
# without a word and the script still said PASS.
solidcraft-cli plugin test --help >/dev/null 2>&1 || fail "this solidcraft-cli has no 'plugin test' (SolidCraft 0.45 or newer needed)"
solidcraft-cli plugin test gen-design-engine --require-cases > plugin-test.out 2>&1 || fail "plugin test: $(cat plugin-test.out)"
echo "plugin test: $(tail -n 1 plugin-test.out)"

# 6. The saved design reopens and keeps its materials with no plugin present.
rm -rf gen-design-engine
echo '[{"command":"inspect.measure","params":{}}]' > reopen.json
solidcraft-cli run reopen.json --in all.sc --results --json-out reopen.out --quiet
# every library material is still on a body (names from the library, not a guess at the name)
want_names=$(jq -r '[.materials[].name] | sort | join("|")' "$root/materials/library.json")
got_names=$(jq -r '[.[0].bodies[].material] | unique | map(select(. != "Default")) | sort | join("|")' reopen.out)
[ "$got_names" = "$want_names" ] || fail "reopened design lost materials: $(diff <(tr '|' '\n' <<<"$want_names") <(tr '|' '\n' <<<"$got_names") | head -5)"
echo "saved design reopens without the plugin; all $n materials kept"
echo "PASS"
