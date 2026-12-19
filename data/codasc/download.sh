#!/bin/bash
# Download the CODASC (KIT) tree-free case data, the approaching-flow profile and the geometry drawings.
# Terms of use: scientific, non-commercial; publications must cite "CODASC data base, Laboratory of Building- and Environmental
# Aerodynamics, IfH, Karlsruhe Institute of Technology (KIT)". The data are not included in the repository.
set -e; cd "$(dirname "$0")"; B=https://www.umweltaerodynamik.de/bilder-originale/CODA
mkdir -p data drawings figures literature
for wh in 1 2; do for a in 00 45 90; do for w in A B; do
  curl -sSL -m 60 -o "data/${wh}_${a}_0,0_000_${w}.txt" "$B/conzdata_dat/${wh}_${a}_0,0_000_${w}.txt"; done; done; done
curl -sSL -m 60 -o approaching_flow_wind_tunnel.htm "$B/approaching%20flow%20wind%20tunnel.htm"
curl -sSL -m 60 -o Terms_and_Conditions.htm "$B/Terms%20and%20Conditions.htm"
for f in sketch_01 sketch_02 sketch_03 sketch_07 sketch_08; do
  for ext in jpg JPG; do curl -sSfL -m 60 -o "drawings/${f}_l.jpg" "$B/figures/${f}%20l.$ext" && break || true; done; done
curl -sSL -m 60 -o literature/harmo15_H15-142.pdf https://www.harmo.org/Conferences/Proceedings/_Madrid/publishedSections/H15-142.pdf
# approaching-flow table -> codasc_approaching_flow.csv
python3 - <<'P'
import re
t = re.sub(r'\s+', ' ', re.sub(r'<[^>]*>', ' ', open('approaching_flow_wind_tunnel.htm', encoding='latin-1').read().replace('&nbsp;', ' ')))
nums = re.search(r'\[%\] \[%\] \[%\] \[%\] (.*?) <a|\[%\] \[%\] \[%\] \[%\] ([0-9. ]+)', t)
s = (nums.group(1) or nums.group(2)).split()
rows = [s[i:i+10] for i in range(0, len(s) - len(s) % 10, 10) if all(re.fullmatch(r'[0-9.]+', x) for x in s[i:i+10])]
open('codasc_approaching_flow.csv', 'w').write('z_m,u_ms,sig_u,sig_v,sig_w,tke_m2s2,Iu_pct,Iv_pct,Iw_pct,Iuvw_pct\n' + '\n'.join(','.join(r) for r in rows) + '\n')
print(len(rows), "profile rows")
P
echo "Done: $(ls data | wc -l) data files"
