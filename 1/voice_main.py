import numpy as np
import soundfile as sf
import matplotlib.pyplot as plt
from numpy.fft import rfft, rfftfreq
from scipy.io import wavfile

y, fs = sf.read("voice.wav")
if y.ndim > 1:
    y = y.mean(axis=1)
N = len(y)
print(f"fs (из файла) = {fs} Гц, отсчётов = {N}, длительность = {N/fs:.2f} с")

info = sf.info("voice.wav")
dur = info.frames / info.samplerate
print(f"fs (вычислено) = {N/dur:.0f} Гц; память float64 = {N*8/2**20:.2f} МиБ")

def amp_spectrum(sig, fs):
    X = np.abs(rfft(sig)) / len(sig)
    return rfftfreq(len(sig), 1 / fs), X

fr, X = amp_spectrum(y, fs)

cum = np.cumsum(X**2) / np.sum(X**2)
f_max = fr[np.searchsorted(cum, 0.999)]
print(f"f_max (99.9 % энергии) = {f_max:.0f} Гц -> fs_min > {2*f_max:.0f} Гц")
for p in (0.99, 0.999):
    print(f"f_max ({p*100:.1f} % энергии) = {fr[np.searchsorted(cum, p)]:.0f} Гц")
sm = np.convolve(X, np.ones(501)/501, mode="same")
for db in (40, 60):
    idx = np.where(20*np.log10(sm/sm.max() + 1e-12) > -db)[0]
    print(f"f_max (уровень > -{db} дБ от пика сглаженного спектра) = {fr[idx[-1]]:.0f} Гц")
print(f"Частота пика (доминирующая) = {fr[np.argmax(X)]:.0f} Гц  (это НЕ f_max!)")

from scipy.signal import decimate
y1 = y[::10]; fs1 = fs / 10
y2 = decimate(y, 10, zero_phase=True)
sf.write("voice_down10.wav", y1, int(fs1))
sf.write("voice_down10_filtered.wav", y2, int(fs1))

fr1, X1 = amp_spectrum(y1, fs1)
fr2, X2 = amp_spectrum(y2, fs1)
print(f"После прореживания: fs = {fs1:.0f} Гц, спектр до {fs1/2:.0f} Гц")

fig, ax = plt.subplots(3, 1, figsize=(10, 9))
ax[0].plot(fr, X); ax[0].set_title(f"Оригинал, fs = {fs} Гц"); ax[0].set_xlim(0, fs/2)
ax[1].plot(fr1, X1); ax[1].set_title(f"Прореживание в 10 раз (без фильтра), fs = {fs1:.0f} Гц")
ax[2].plot(fr2, X2); ax[2].set_title("Прореживание в 10 раз с ФНЧ (decimate)")
for a in ax: a.set_xlabel("Частота, Гц"); a.set_ylabel("Амплитуда"); a.grid(True)
plt.tight_layout(); plt.savefig("voice_spectrum.png", dpi=150)

t = np.arange(N) / fs
plt.figure(figsize=(10, 3)); plt.plot(t, y); plt.xlabel("Время, с")
plt.title("Голос во временной области"); plt.grid(True); plt.tight_layout()
plt.savefig("voice_time.png", dpi=150)