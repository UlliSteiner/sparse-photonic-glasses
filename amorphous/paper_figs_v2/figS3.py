"""Fig. S2  Numerical convergence (194 nm arrested liquid of the first protocol, phi = 0.50; light from air, black backing).
Thickness series and 300-800 nm panels removed 24 Dec 2026 (old version: tmp backup figS3.bak.py)."""
from style import *
fig, ax = plt.subplots(figsize=(W1, 5.6 * CM)); fig.subplots_adjust(left=0.15, right=0.97, bottom=0.17, top=0.97)
w1, R1 = meep('glass_PACSlock194airA_PS'); w2, R2 = t3d('PACSlock194air_s20', pols=('x',)); w3, R3 = t3d('PACSlock194air_s30', pols=('x',))
ax.plot(w1, R1, color='#909090', lw=1.0, label=f'Meep, 25 nm grid (pol. avg.): $C$* {colour(w1, R1)["C"]:.1f}')
ax.plot(w2, R2, color=C['pacs'], lw=1.0, label=f'Tidy3D, 20 steps/$\\lambda$ ($x$): $C$* {colour(w2, R2)["C"]:.1f}')
ax.plot(w3, R3, color='#0e3d7e', lw=0.8, ls='--', label=f'Tidy3D, 30 steps/$\\lambda$ ($x$): $C$* {colour(w3, R3)["C"]:.1f}')
ax.set_xlim(400, 780); ax.set_ylim(0, 0.55); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance'); ax.legend(loc='upper right', fontsize=5.5)
save(fig, 'FigS3_thickness_UV_convergence')
