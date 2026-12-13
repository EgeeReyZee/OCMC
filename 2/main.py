import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from scipy.optimize import brentq

# ======================= ИСХОДНЫЕ ДАННЫЕ =======================
TX_BS = 46.0        # мощность передатчика BS, дБм
TX_UE = 24.0        # мощность передатчика UE, дБм
G_BS = 21.0         # усиление антенны BS, дБи
PEN = 15.0          # запас на проникновение, дБ
IM = 1.0            # запас на интерференцию, дБ
F_MHZ = 1800.0      # частота, МГц (1.8 ГГц)
BW_UL, BW_DL = 10e6, 20e6            # полосы, Гц
NF_BS, NF_UE = 2.4, 6.0              # коэффициенты шума, дБ
SINR_DL, SINR_UL = 2.0, 4.0          # требуемое SINR, дБ
MIMO_GAIN = 3.0     # MIMO 2x2: +3 дБ (рис. 2.4 методички)
SECTORS = 3         # секторов на BS
AREA_TOTAL = 100.0  # км^2, вся территория
AREA_MICRO = 4.0    # км^2, торговые и бизнес-центры (микро/фемто)
# БС с фидером: фидер 2 дБ + МШУ 0.4 дБ + джампер 0.5 дБ (рис. 2.4 методички)
FEEDER_LOSS = 2.0 + 0.4 + 0.5

# ============================ ДОПУЩЕНИЯ =====================================
H_BS = 30.0         # высота подвеса антенны БС, м (диапазон применимости 30-200 м)
H_MS = 1.5          # высота антенны UE, м
CLUTTER = "U"       # тип местности для COST231: DU, U, SU, RURAL, ROAD
# параметры Walfish-Ikegami (в задании не заданы)
WI_DH, WI_W, WI_B, WI_PHI = 15.0, 20.0, 40.0, 90.0   # высота зданий, ширина улиц, расстояние между зданиями, угол
# Площадь сайта в зависимости от числа секторов (рис. 2.7 методички)
SITE_K = {6: 2.6, 2: 1.73, 3: 1.95}
MICRO_INSIDE_TOTAL = True   # True: 4 км^2 входят в 100 км^2 (макро покрывает 96 км^2)

C = 3e8
lg = np.log10

def thermal_noise(bw):
    return -174 + 10 * lg(bw)

def rx_sens(nf, bw, sinr):
    return nf + thermal_noise(bw) + sinr

rxs_ue = rx_sens(NF_UE, BW_DL, SINR_DL)
rxs_bs = rx_sens(NF_BS, BW_UL, SINR_UL)
mapl_dl = TX_BS - FEEDER_LOSS + G_BS + MIMO_GAIN - IM - PEN - rxs_ue
mapl_ul = TX_UE - FEEDER_LOSS + G_BS + MIMO_GAIN - IM - PEN - rxs_bs

print("=== Чувствительность ===")
print(f"Тепловой шум DL ({BW_DL/1e6:.0f} МГц): {thermal_noise(BW_DL):.2f} дБм; UL ({BW_UL/1e6:.0f} МГц): {thermal_noise(BW_UL):.2f} дБм")
print(f"RxSens UE (DL) = {rxs_ue:.2f} дБм;  RxSens BS (UL) = {rxs_bs:.2f} дБм")
print(f"FeederLoss = {FEEDER_LOSS:.1f} дБ, MIMOGain = {MIMO_GAIN:.0f} дБ")
print(f"MAPL_DL = {mapl_dl:.2f} дБ;  MAPL_UL = {mapl_ul:.2f} дБ")

def pl_fspm(d_m, f_mhz=F_MHZ):
    return 20 * lg(4 * np.pi * d_m * f_mhz * 1e6 / C)

def pl_uminlos(d_m, f_mhz=F_MHZ):
    return 26 * lg(f_mhz / 1e3) + 22.7 + 36.7 * lg(d_m)

def pl_cost231(d_m, f=F_MHZ, hbs=H_BS, hms=H_MS, clutter=CLUTTER):
    """(2.4)-(2.7): f в МГц, d в км внутри формулы (на входе d в метрах)."""
    d = np.asarray(d_m, dtype=float) / 1e3
    A, B = (69.55, 26.16) if f < 1500 else (46.3, 33.9)
    if clutter in ("DU", "U"):                         
        a = 3.2 * lg(11.75 * hms) ** 2 - 4.97
    else:
        a = (1.1 * lg(f) - 0.7) * hms - (1.56 * lg(f) - 0.8)
    Lcl = {"DU": 3.0, "U": 0.0, 
           "SU": -(2 * lg(f / 28) ** 2 + 5.4),
           "RURAL": -(4.78 * lg(f) ** 2 - 18.33 * lg(f) + 40.94),
           "ROAD": -(4.78 * lg(f) ** 2 - 18.33 * lg(f) + 35.94)}[clutter]
    s = np.where(d >= 1, 44.9 - 6.55 * lg(f),
                 (47.88 + 13.9 * lg(f) - 13.9 * lg(hbs)) / lg(50))
    return A + B * lg(f) - 13.82 * lg(hbs) - a + s * lg(d) + Lcl

def pl_wi_nlos(d_m, f=F_MHZ, hbs=H_BS, hms=H_MS, dh=WI_DH, w=WI_W, b=WI_B, phi=WI_PHI):
    """COST231 Walfish-Ikegami, NLOS (2.9)-(2.16); d в км, f в МГц."""
    d = np.asarray(d_m, dtype=float) / 1e3
    L0 = 32.44 + 20 * lg(f) + 20 * lg(d)     
    if phi < 35:   Lori = -10 + 0.354 * phi  
    elif phi < 55: Lori = 2.5 + 0.075 * (phi - 35)
    else:          Lori = 4.0 - 0.114 * (phi - 55)
    L2 = -16.9 - 10 * lg(w) + 10 * lg(f) + 20 * lg(dh - hms) + Lori
    if hbs > dh:
        L11, ka, kd = -18 * lg(1 + hbs - dh), 54.0, 18.0 
    else:
        L11 = 0.0
        ka = np.where(d > 0.5, 54 - 0.8 * (hbs - dh), 54 - 0.8 * (hbs - dh) * d / 0.5)
        kd = 18 - 15 * (hbs - dh) / dh
    kf = -4 + 0.7 * (f / 925 - 1)                        
    L1 = L11 + ka + kd * lg(d) + kf * lg(f) - 9 * lg(b)  
    return np.where(L1 + L2 > 0, L0 + L1 + L2, L0)      

def radius(model, mapl, lo=1.0, hi=1e6, **kw):
    """Расстояние (м), на котором PL(d) = MAPL."""
    return brentq(lambda x: float(model(x, **kw)) - mapl, lo, hi)

models = {"FSPM": pl_fspm, "UMiNLOS": pl_uminlos,
          "COST231 Hata": pl_cost231, "Walfish-Ikegami (NLOS)": pl_wi_nlos}
print("\n=== Радиусы по моделям, м ===")
print(f"{'Модель':26} {'UL':>9} {'DL':>9} {'R=min':>9}")
rad = {}
for name, m in models.items():
    ru, rd = radius(m, mapl_ul), radius(m, mapl_dl)
    rad[name] = (ru, rd)
    print(f"{name:26} {ru:9.0f} {rd:9.0f} {min(ru, rd):9.0f}")

print("\n=== COST231 Hata: чувствительность к типу местности ===")
for cl in ("DU", "U", "SU", "RURAL", "ROAD"):
    ru = radius(pl_cost231, mapl_ul, clutter=cl); rd = radius(pl_cost231, mapl_dl, clutter=cl)
    Rm = min(ru, rd) / 1e3
    n_cl = int(np.ceil((AREA_TOTAL - AREA_MICRO if MICRO_INSIDE_TOTAL else AREA_TOTAL) / (SITE_K[SECTORS] * Rm ** 2)))
    print(f"{cl:6} R_UL={ru/1e3:.3f} км  R_DL={rd/1e3:.3f} км  -> число БС на макро-территории: {n_cl}")

k = SITE_K[SECTORS]
def n_sites(R_km, area):
    S = k * R_km ** 2
    return S, area / S, int(np.ceil(area / S))

R_macro = min(rad["COST231 Hata"]) / 1e3
R_micro = min(rad["UMiNLOS"]) / 1e3
area_macro = AREA_TOTAL - AREA_MICRO if MICRO_INSIDE_TOTAL else AREA_TOTAL
S1, N1f, N1 = n_sites(R_macro, area_macro)
S2, N2f, N2 = n_sites(R_micro, AREA_MICRO)
print("\n=== Площадь сайта и число БС ===")
print(f"Макро (COST231 Hata, {CLUTTER}): R={R_macro:.3f} км, S={k}*R^2={S1:.3f} км2, "
      f"на {area_macro:.0f} км2 -> {N1f:.1f} -> {N1} БС")
print(f"Микро/фемто (UMiNLOS): R={R_micro*1e3:.0f} м, S={S2:.3f} км2, на {AREA_MICRO:.0f} км2 -> {N2f:.2f} -> {N2} БС")
print(f"Итого: {N1 + N2} сайтов")
_, _, N1_alt = n_sites(R_macro, AREA_TOTAL)
print(f"(если макро покрывает все {AREA_TOTAL:.0f} км2: {N1_alt} БС)")

d = np.logspace(1, np.log10(5000), 600)
plt.figure(figsize=(10, 5))
for name, m in models.items():
    plt.semilogx(d, m(d), label=name)
plt.axhline(mapl_ul, color="b", ls="-", lw=1, label=f"MAPL_UL = {mapl_ul:.1f} дБ")
plt.axhline(mapl_dl, color="g", ls="--", lw=1, label=f"MAPL_DL = {mapl_dl:.1f} дБ")
plt.xlabel("Расстояние между приёмником и передатчиком, м"); plt.ylabel("Потери сигнала, дБ")
plt.title(f"Потери мощности по моделям распространения, f = {F_MHZ/1e3:.1f} ГГц")
plt.ylim(50, 170); plt.grid(True, which="both", alpha=.4); plt.legend(loc="lower right")
plt.tight_layout(); plt.savefig("pl_models.png", dpi=150); plt.close()

def radius_plot(model, name, fname, dmax, **kw):
    dd = np.linspace(5, dmax, 800)
    ru, rd = radius(model, mapl_ul, **kw), radius(model, mapl_dl, **kw)
    plt.figure(figsize=(10, 5))
    plt.plot(dd, model(dd, **kw), "r", label=name)
    plt.axhline(mapl_ul, color="b", label=f"MAPL_UL = {mapl_ul:.1f} дБ")
    plt.axhline(mapl_dl, color="g", ls="--", label=f"MAPL_DL = {mapl_dl:.1f} дБ")
    plt.vlines(ru, 0, mapl_ul, colors="b", lw=2); plt.vlines(rd, 0, mapl_dl, colors="g", lw=2)
    plt.text(ru - 0.015*dmax, mapl_ul - 12, f"d_UL = {ru:.0f} м", color="b", ha="right", fontsize=11)
    plt.text(rd - 0.015*dmax, mapl_dl - 12, f"d_DL = {rd:.0f} м", color="g", ha="right", fontsize=11)
    plt.xlabel("Расстояние между приёмником и передатчиком, м"); plt.ylabel("Потери сигнала, дБ")
    plt.title(f"Определение радиуса соты: {name}")
    plt.ylim(60, mapl_dl + 15); plt.xlim(0, dmax); plt.grid(True); plt.legend(loc="lower right")
    plt.tight_layout(); plt.savefig(fname, dpi=150); plt.close()

radius_plot(pl_cost231, f"COST231 Hata ({CLUTTER}, {F_MHZ:.0f} МГц)", "radius_macro.png", 3000)
radius_plot(pl_uminlos, f"UMiNLOS ({F_MHZ/1e3:.1f} ГГц)", "radius_micro.png", 1600)