cd "${1:-crystals}"
for c in *; do for r in ref fix_e8 fix_e14 master_e8 master_e14; do f=$c/$r/run.out; [ -f $f ] || continue
ec=$(grep -a "RPA correlation energy E_c^RPA:" $f | tail -1 | awk '{print $NF}'); ex=$(grep -a "Exact exchange energy E^EXX:" $f | tail -1 | awk '{print $NF}')
tot=$(grep -a "ENERGY| Total FORCE_EVAL" $f | tail -1 | awk '{print $NF}')
printf "%s %s %s %s %s\n" $c $r "${ec:--}" "${ex:--}" "${tot:--}"; done; done
