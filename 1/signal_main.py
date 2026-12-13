import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from numpy.fft import fft, fftfreq

A, f, phi0 = 8.0, 18.0, np.pi / 3
y = lambda t: A * np.sin(2 * np.pi * f * t + phi0)

t_c = np.linspace(0, 1, 5000)
plt.figure(figsize=(10, 4))
plt.plot(t_c, y(t_c))
plt.title("Непрерывный сигнал y(t) = 8 sin(2π·18·t + π/3)")
plt.xlabel("Время, с"); plt.ylabel("Амплитуда"); plt.grid(True)
plt.tight_layout(); plt.savefig("continuous_signal.png", dpi=150); plt.close()

f_max = f
fs_min = 2 * f_max
print(f"f_max = {f_max} Гц; fs_min > {fs_min} Гц")

def sinc_restore(t_s, x_s, fs, t_new):
    """Восстановление по Котельникову (sinc-интерполяция)."""
    return np.array([np.sum(x_s * np.sinc(fs * (tt - t_s))) for tt in t_new])

def run(fs, tag):
    N = int(fs * 1.0)
    t_s = np.arange(N) / fs
    x = y(t_s)             
    X = fft(x)             
    fr = fftfreq(N, 1 / fs)
    amp = 2 * np.abs(X) / N
    k = fr >= 0
    peak = fr[k][np.argmax(amp[k])]
    print(f"[{tag}] fs={fs} Гц, N={N}, память float64={N*8} Б, "
          f"пик спектра={peak} Гц, амплитуда={amp[k].max():.3f}, "
          f"спектр (+/-) занимает [{-fs/2:.0f}; {fs/2:.0f}) Гц")

    t_d = np.linspace(0, t_s[-1], 5000)
    lin = np.interp(t_d, t_s, x)
    snc = sinc_restore(t_s, x, fs, t_d)
    fig, ax = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    for a, rec, name in zip(ax, (lin, snc), ("линейное соединение отсчётов", "sinc-интерполяция (Котельников)")):
        a.plot(t_c, y(t_c), "b-", alpha=.5, label="оригинал")
        a.plot(t_d, rec, "r--", label=name)
        a.stem(t_s, x, linefmt="k-", markerfmt="ko", basefmt=" ")
        a.set_title(f"fs = {fs:.0f} Гц: {name}"); a.legend(loc="upper right"); a.grid(True)
        a.set_ylabel("Амплитуда")
    ax[1].set_xlabel("Время, с")
    plt.tight_layout(); plt.savefig(f"sampling_{int(fs)}.png", dpi=150); plt.close()
    mid = (t_d > 0.2) & (t_d < t_s[-1] - 0.2)
    e_lin = np.sqrt(np.mean((lin - y(t_d))[mid]**2)); e_snc = np.sqrt(np.mean((snc - y(t_d))[mid]**2))
    print(f"[{tag}] СКО восстановления: линия={e_lin:.3f}, sinc={e_snc:.3f}")

    plt.figure(figsize=(10, 4))
    plt.stem(fr[k], amp[k], basefmt=" ")
    plt.title(f"Амплитудный спектр, fs = {fs:.0f} Гц")
    plt.xlabel("Частота, Гц"); plt.ylabel("Амплитуда"); plt.grid(True)
    plt.tight_layout(); plt.savefig(f"spectrum_{int(fs)}.png", dpi=150); plt.close()

    Xs = np.fft.fftshift(X); frs = np.fft.fftshift(fr)
    ph = np.angle(Xs); ph[np.abs(Xs) < 1e-6 * np.abs(Xs).max()] = 0
    plt.figure(figsize=(10, 4))
    plt.stem(frs, ph, linefmt="m-", markerfmt="mo", basefmt=" ")
    plt.title(f"Фазовый спектр, fs = {fs:.0f} Гц"); plt.xlabel("Частота, Гц")
    plt.ylabel("Фаза, рад"); plt.grid(True); plt.tight_layout()
    plt.savefig(f"phase_{int(fs)}.png", dpi=150); plt.close()
    i = np.argmax(np.abs(Xs) * (frs > 0))
    j = np.argmin(np.abs(frs + frs[i]))
    print(f"[{tag}] фаза на +{frs[i]:.0f} Гц = {ph[i]:.4f} рад (теория: pi/3 - pi/2 = {np.pi/3-np.pi/2:.4f}), "
          f"на -{frs[i]:.0f} Гц = {ph[j]:.4f} рад")
    return t_s, x, fr, k

fs1 = 40.0
t_s, x, fr, k = run(fs1, "fs=40")
run(4 * fs1, "fs=160")

def quantize(sig, bits, vmin=-A, vmax=A):
    L = 2**bits - 1
    code = np.clip(np.round((sig - vmin) / (vmax - vmin) * L), 0, L)
    return code / L * (vmax - vmin) + vmin

N = len(x)
X0 = 2 * np.abs(fft(x)) / N
print("\nРазрядность | ср. абс. ошибка | макс. ошибка")
for n in (3, 4, 5, 6):
    xq = quantize(x, n)
    err = np.abs(x - xq)
    print(f"{n:^11} | {err.mean():.6f}      | {err.max():.6f}")
    Xq = 2 * np.abs(fft(xq)) / N
    spur = np.delete(Xq[k], np.argmax(Xq[k])).max()
    sqnr = 10*np.log10(np.mean(x**2)/np.mean((x-xq)**2))
    print(f"    пик={Xq[k].max():.3f}, макс. побочная составляющая={spur:.3f} ({spur/Xq[k].max()*100:.1f} % от пика), "
          f"SQNR={sqnr:.1f} дБ, Δ/2={2*A/(2**n-1)/2:.3f}")
    plt.figure(figsize=(10, 4))
    plt.stem(fr[k] - 0.15, X0[k], linefmt="b-", markerfmt="bo", basefmt=" ", label="без квантования")
    plt.stem(fr[k] + 0.15, Xq[k], linefmt="r-", markerfmt="ro", basefmt=" ", label=f"{n} бит")
    plt.title(f"Спектр при разрядности АЦП {n} бит"); plt.xlabel("Частота, Гц")
    plt.ylabel("Амплитуда"); plt.legend(); plt.grid(True)
    plt.tight_layout(); plt.savefig(f"spectrum_adc_{n}.png", dpi=150); plt.close()