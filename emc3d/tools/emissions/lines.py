"""Fleet-average NOx EF and line-source strength for a Tashkent 8-lane arterial.
All EFs from EMEP/EEA GB2023 (upd. 2026) Appendix 4 hot functions (eq. 25), evaluated by copert_nox.py.
"""
import csv, sys
rows = list(csv.reader(open(sys.argv[1])))
data = rows[1:]


def ef_fun(cat, fuel, seg, std, slope='', load='', mode=''):
    hits = [x for x in data if x[0] == cat and x[1] == fuel and x[2] == seg and x[3] == std
            and x[5] == 'NOx' and x[7] == slope and x[8] == load and x[6] == mode]
    assert hits, (cat, fuel, seg, std)
    x = hits[0]

    def f(V):
        vmin = float(x[9]); vmax = float(x[10])
        Vc = min(max(V, vmin), vmax)
        a, b, g, d, e, z, h = [float(x[i] or 0) for i in range(11, 18)]
        return (a * Vc * Vc + b * Vc + g + d / Vc) / (e * Vc * Vc + z * Vc + h) * (1 - float(x[18] or 0))
    return f


PC = 'Passenger Cars'; B = 'Buses'; T = 'Heavy Duty Trucks'
cases = {
    'low': dict(pet=ef_fun(PC, 'Petrol', 'Small', 'Euro 4'), lpg=ef_fun(PC, 'LPG Bifuel ~ LPG', 'Small', 'Euro 4'),
                dsl=ef_fun(PC, 'Diesel', 'Small', 'Euro 4'),
                dbus=ef_fun(B, 'Diesel', 'Urban Buses Standard 15 - 18 t', 'Euro III', '0', '0.5'),
                cbus=ef_fun(B, 'CNG', 'Urban CNG Buses', 'EEV'),
                trk=ef_fun(T, 'Diesel', 'Rigid <=7,5 t', 'Euro III', '0', '0.5'),
                ev=88496 / 637706, vfree=50, vq=10, s=1600, gC=0.40, k=120,
                idle=dict(car=0.6, dcar=2.69, bus=30.343, trk=17.85)),
    'central': dict(pet=ef_fun(PC, 'Petrol', 'Small', 'Euro 2'), lpg=ef_fun(PC, 'LPG Bifuel ~ LPG', 'Small', 'Euro 2'),
                    dsl=ef_fun(PC, 'Diesel', 'Small', 'Euro 3'),
                    dbus=ef_fun(B, 'Diesel', 'Urban Buses Standard 15 - 18 t', 'Euro III', '0', '0.5'),
                    cbus=ef_fun(B, 'CNG', 'Urban CNG Buses', 'Euro III', mode='Urban Peak'),
                    trk=ef_fun(T, 'Diesel', 'Rigid 7,5 - 12 t', 'Euro III', '0', '0.5'),
                    ev=88496 / 637706, vfree=40, vq=7, s=1800, gC=0.45, k=131,
                    idle=dict(car=3.515, dcar=2.69, bus=33.763, trk=24.325)),
    'high': dict(pet=ef_fun(PC, 'Petrol', 'Small', 'Euro 1'), lpg=ef_fun(PC, 'LPG Bifuel ~ LPG', 'Small', 'Euro 1'),
                 dsl=ef_fun(PC, 'Diesel', 'Small', 'Euro 2'),
                 dbus=ef_fun(B, 'Diesel', 'Urban Buses Standard 15 - 18 t', 'Euro II', '0', '0.5'),
                 cbus=ef_fun(B, 'CNG', 'Urban CNG Buses', 'Euro II', mode='Urban Peak'),
                 trk=ef_fun(T, 'Diesel', 'Rigid 12 - 14 t', 'Euro II', '0', '0.5'),
                 ev=0.0, vfree=30, vq=5, s=1900, gC=0.50, k=150,
                 idle=dict(car=4.065, dcar=2.69, bus=86.0, trk=30.343)),
}
# composition (vehicle counts) -- Kutlimuratov & Mukhitdinov 2022: cars 95 %, buses 3 %, trucks 2 %
sh_car, sh_bus, sh_trk = 0.95, 0.03, 0.02
# ICE car fuel split, stat.uz / UzDaily (1 Jan 2022): CNG 65, petrol 24.4, LPG 8.4, diesel 2.2
f_cng, f_pet, f_lpg, f_dsl = 0.65, 0.244, 0.084, 0.022
# Toshshahartranskhizmat Dec 2023: diesel 672, CNG 1020, electric 324
nb = 672 + 1020 + 324
b_dsl, b_cng, b_el = 672 / nb, 1020 / nb, 324 / nb
# f-NO2, GB2023 Table 3-87 suggested values
FNO2 = dict(low=dict(pet=0.03, cng=0.03, lpg=0.05, dsl=0.55, dbus=0.14, cbus=None, trk=0.14),
            central=dict(pet=0.04, cng=0.04, lpg=0.05, dsl=0.25, dbus=0.14, cbus=None, trk=0.14),
            high=dict(pet=0.04, cng=0.04, lpg=0.05, dsl=0.11, dbus=0.11, cbus=None, trk=0.11))


def fleet(c, V):
    ice = sh_car * (1 - c['ev'])
    parts = {
        'pet': ice * f_pet * c['pet'](V),
        'cng': ice * f_cng * c['pet'](V),   # CNG car = petrol function of same Euro class (GB2023 does this for Euro 4)
        'lpg': ice * f_lpg * c['lpg'](V),
        'dsl': ice * f_dsl * c['dsl'](V),
        'dbus': sh_bus * b_dsl * c['dbus'](V),
        'cbus': sh_bus * b_cng * c['cbus'](V),
        'trk': sh_trk * c['trk'](V),
    }
    return sum(parts.values()), parts


def idle_fleet(c):
    ice = sh_car * (1 - c['ev'])
    i = c['idle']
    parts = dict(car=ice * (1 - f_dsl) * i['car'], dcar=ice * f_dsl * i['dcar'],
                 bus=sh_bus * (b_dsl + b_cng) * i['bus'], trk=sh_trk * i['trk'])
    return sum(parts.values()), parts


print(f'bus split diesel {b_dsl:.3f} CNG {b_cng:.3f} el {b_el:.3f}; EV share {88496/637706:.3f}')
for name, c in cases.items():
    F = c['s'] * c['gC']
    efF, pF = fleet(c, c['vfree'])
    efQ, pQ = fleet(c, c['vq'])
    eid, pid = idle_fleet(c)
    print(f'\n=== {name}: s={c["s"]} g/C={c["gC"]} -> F_lane={F:.0f} veh/h/ln; k={c["k"]} veh/km/ln; v_queue(F/k)={F/c["k"]:.1f} km/h')
    print(f' EF_fleet free ({c["vfree"]} km/h) = {efF:.3f} g/km/veh  shares: ' + ', '.join(f'{k}:{v/efF*100:.0f}%' for k, v in pF.items()))
    print(f' EF_fleet queue ({c["vq"]} km/h) = {efQ:.3f} g/km/veh  shares: ' + ', '.join(f'{k}:{v/efQ*100:.0f}%' for k, v in pQ.items()))
    print(f' idle fleet = {eid:.2f} g/h/veh  shares: ' + ', '.join(f'{k}:{v/eid*100:.0f}%' for k, v in pid.items()))
    qlane_free = F * efF / 3.6
    q8_free = 8 * qlane_free
    qlane_qA = F * efQ / 3.6
    qlane_qB = c['k'] / 1000 * eid * 1e6 / 3600
    print(f' q free: per lane {qlane_free:.0f} ug/m/s ; 8 lanes {q8_free:.0f} ug/m/s')
    print(f' q queue lane A (F*EF(vq)) {qlane_qA:.0f} ; B (k*idle) {qlane_qB:.0f} ug/m/s per lane')
    print(f' 4-lane queue A {4*qlane_qA:.0f}, B {4*qlane_qB:.0f}; 8-lane cross-section at queue (4 queue A + 4 outbound free) {4*qlane_qA+4*qlane_free:.0f}')
    # f-NO2 weighting (NOx mass weighted) using free-flow parts; CNG bus f unknown -> bracket 0.03..0.14
    fn = FNO2[name]
    for fc in (0.03, 0.14):
        num = sum(pF[k] * (fn[k] if fn[k] is not None else fc) for k in pF)
        print(f'  f-NO2 fleet (free flow, CNG-bus f={fc}) = {num/efF*100:.1f} %')
    # daily-average variant (central only): 0.42 * peak (Universum: peak 5,500 of 55,000/day -> daily mean/peak = (55000/24)/5500)
# sensitivity: share of ICE cars without functioning catalyst (open loop function) in central case
c = cases['central']
ol = ef_fun(PC, 'Petrol', 'Small', 'Open Loop')
for x in (0.1, 0.3):
    ice = sh_car * (1 - c['ev'])
    base, _ = fleet(c, 40)
    add = ice * (f_pet + f_cng) * x * (ol(40) - c['pet'](40))
    print(f'no-cat share {x}: EF_fleet(40) {base:.3f} -> {base+add:.3f} g/km')
print('daily mean / peak ratio from Universum (55000/24)/5500 =', round(55000 / 24 / 5500, 3))
print('Universum peak per approach lane 5509/14 =', round(5509 / 14))
