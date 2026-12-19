"""Evaluate EMEP/EEA Guidebook 2023 (update 2026) Appendix 4 hot NOx speed functions.
EF = (a V^2 + b V + g + d/V) / (e V^2 + z V + h) * (1 - RF)
Speeds below the validity minimum are clamped to the minimum (COPERT practice).
"""
import csv, sys

rows = list(csv.reader(open(sys.argv[1])))
H = rows[0]
data = rows[1:]

SPEEDS = [5, 10, 15, 20, 30, 40, 50]


def ef(x, V):
    vmin = float(x[9] or 0); vmax = float(x[10] or 999)
    Vc = min(max(V, vmin), vmax)
    a, b, g, d, e, z, h = [float(x[i] or 0) for i in range(11, 18)]
    rf = float(x[18] or 0)
    # RF stored as fraction (e.g. 0.135) in this workbook
    num = a * Vc * Vc + b * Vc + g + d / Vc
    den = e * Vc * Vc + z * Vc + h
    return num / den * (1 - rf), vmin, vmax


def show(cat, fuel, seg, stds, slope='', load='', tech=None, pol='NOx', mode=''):
    for s in stds:
        hits = [x for x in data if x[0] == cat and x[1] == fuel and x[2] == seg and x[3] == s
                and x[5] == pol and x[7] == slope and x[8] == load and x[6] == mode
                and (tech is None or x[4] == tech)]
        if not hits:
            print(f'{cat}|{fuel}|{seg}|{s}: NOT FOUND'); continue
        x = hits[0]
        vals = [ef(x, V)[0] for V in SPEEDS]
        vmin, vmax = ef(x, 30)[1:]
        print(f'{cat[:6]}|{fuel}|{seg}|{s}|{x[4]}|slope={slope} load={load} [{vmin:.0f}-{vmax:.0f}] ' +
              ' '.join(f'{V}:{v:.3f}' for V, v in zip(SPEEDS, vals)) + f'  (n={len(hits)})')


print('speeds', SPEEDS)
show('Passenger Cars', 'Petrol', 'Small', ['Euro 2', 'Euro 3', 'Euro 4', 'Euro 5', 'Euro 6 a/b/c'], tech=None)
show('Passenger Cars', 'Petrol', 'Medium', ['Euro 2', 'Euro 3', 'Euro 4', 'Euro 5'], tech=None)
show('Passenger Cars', 'Petrol', 'Mini', ['Euro 4', 'Euro 5'], tech=None)
for f in ['CNG Bifuel ~ CNG', 'CNG Bifuel ~ Petrol', 'LPG Bifuel ~ LPG']:
    for seg in ['Small', 'Medium']:
        stds = sorted(set(x[3] for x in data if x[0] == 'Passenger Cars' and x[1] == f and x[2] == seg and x[5] == 'NOx'))
        show('Passenger Cars', f, seg, stds)
show('Passenger Cars', 'Diesel', 'Medium', ['Euro 3', 'Euro 4', 'Euro 5', 'Euro 6 a/b/c'])
for seg in ['N1-I', 'N1-II', 'N1-III']:
    show('Light Commercial Vehicles', 'Petrol', seg, ['Euro 3', 'Euro 4', 'Euro 5'])
    show('Light Commercial Vehicles', 'Diesel', seg, ['Euro 3', 'Euro 4', 'Euro 5'])
for load in ['0', '0.5', '1']:
    show('Buses', 'Diesel', 'Urban Buses Standard 15 - 18 t', ['Euro II', 'Euro III', 'Euro IV', 'Euro V', 'Euro VI A/B/C'], slope='0', load=load)
show('Buses', 'Diesel', 'Urban Buses Midi <=15 t', ['Euro II', 'Euro III', 'Euro IV', 'Euro V'], slope='0', load='0.5')
show('Buses', 'Diesel', 'Urban Buses Articulated >18 t', ['Euro II', 'Euro III', 'Euro V'], slope='0', load='0.5')
for seg in ['Urban CNG Buses', 'Urban CNG Buses <=15 t', 'Urban CNG Buses 15 - 18 t', 'Urban CNG Buses >18 t']:
    hits = [x for x in data if x[0] == 'Buses' and x[1] == 'CNG' and x[2] == seg and x[5] == 'NOx']
    for x in hits[:20]:
        vals = [ef(x, V)[0] for V in SPEEDS]
        print('CNGbus', seg, x[3], x[4], 'mode=', x[6], 'slope=', x[7], 'load=', x[8], f'[{x[9]}-{x[10]}]',
              ' '.join(f'{V}:{v:.3f}' for V, v in zip(SPEEDS, vals)))
for seg in ['Rigid <=7,5 t', 'Rigid 12 - 14 t', 'Rigid 20 - 26 t', 'Articulated 34 - 40 t']:
    show('Heavy Duty Trucks', 'Diesel', seg, ['Euro II', 'Euro III', 'Euro IV', 'Euro V'], slope='0', load='0.5')
