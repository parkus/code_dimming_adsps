
import ChiantiPy.core as ch
from matplotlib import pyplot as plt
import numpy as np

#%%

ngrid = np.logspace(7.5, 9.5, 10)
Tgrid = np.logspace(5.5, 6.5, 10)

nmesh, Tmesh = np.meshgrid(ngrid, Tgrid)

#%%
ion_lbls = ('fe_11', 'fe_12', 'fe_13')
G = {}
for ion_lbl in ion_lbls:
    plt.figure()
    ion = ch.ion(ion_lbl, temperature=Tmesh.ravel(), eDensity=nmesh.ravel())
    ion.gofnt(wvlRange=[202, 203], top=1)
    G[ion_lbl] = ion.Gofnt['gofnt'].reshape(10, 10)

#%%

ratio_13_12 = G['fe_13']/G['fe_12']
ratio_13_11 = G['fe_13']/G['fe_11']

print(f'ratio 13/12 min–max = {ratio_13_12.min():.2g}–{ratio_13_12.max():.2g}')
print(f'ratio 13/11 min–max = {ratio_13_11.min():.2g}–{ratio_13_11.max():.2g}')

"""okay so this could vary wildly over the range of density and temp I considered. 
given that the corona covers a range of density and temp, I'm not sure how to handle this."""


#%%

"""now estimate blend at density given by Fe XIII and peak formation temperature of each line"""

#%%

n = 10**8.8 # estimated from first dimming event, doesn't vary much
Tfine = np.logspace(5,7,100)

#%% Tform peaks

ion_lbls = ('fe_11', 'fe_12', 'fe_13')
Tmaxes = {}
Gmaxes = {}
for ion_lbl in ion_lbls:
    plt.figure()
    ion = ch.ion(ion_lbl, temperature=Tfine, eDensity=n)
    ion.gofnt(wvlRange=[202, 203], top=1)
    G = ion.Gofnt['gofnt']
    imx = np.argmax(G)
    Tmx = Tfine[imx]
    Gmx = G[imx]
    Tmaxes[ion_lbl] = Tmx
    Gmaxes[ion_lbl] = Gmx


#%%

plt.close('all')


#%%

ratio_13_12 = Gmaxes['fe_13']/Gmaxes['fe_12']
ratio_13_11 = Gmaxes['fe_13']/Gmaxes['fe_11']


#%% investigate 20.2044 / 20.381 nm blend: Fe XI / XII / XIII only

from pathlib import Path

import plotly.graph_objects as go
from plotly.subplots import make_subplots

# ChiantiPy wavelengths are in Angstroms; 20.1–20.5 nm → 201–205 Å
wvl_nm_lo, wvl_nm_hi = 20.1, 20.5
wavelength = np.linspace(wvl_nm_lo * 10, wvl_nm_hi * 10, 401)
log_ne_grid = [round(x, 1) for x in np.arange(8.0, 9.0 + 1e-9, 0.2)]
temperatures = {
    '1 MK': 1e6,
    '10 MK': 1e7,
}
ion_list = ('fe_11', 'fe_12', 'fe_13')
ion_labels = {
    'fe_11': 'Fe XI',
    'fe_12': 'Fe XII',
    'fe_13': 'Fe XIII',
}
ion_colors = {
    'fe_11': '#1f77b4',
    'fe_12': '#ff7f0e',
    'fe_13': '#2ca02c',
}
# Fe XIII 202.044 Å and 203.81 Å
fe13_lines_nm = (20.2044, 20.381)

out_dir = Path(__file__).resolve().parents[1] / 'scratch'
out_dir.mkdir(exist_ok=True)

# spectra[log_ne][temp_label][ion] = Spectrum instance
spectra = {}
for log_ne in log_ne_grid:
    ne = 10**log_ne
    spectra[log_ne] = {}
    for T_label, T in temperatures.items():
        spectra[log_ne][T_label] = {}
        for ion in ion_list:
            print(f'Computing {ion_labels[ion]} at T = {T_label}, log10(ne) = {log_ne:.1f}')
            spectra[log_ne][T_label][ion] = ch.spectrum(
                temperature=T,
                eDensity=ne,
                wavelength=wavelength,
                ionList=[ion],
                doLines=True,
                doContinuum=False,
                verbose=False,
            )

#%% plotly HTML series over density

for log_ne in log_ne_grid:
    out_path = out_dir / f'fe13_blend_spectra_20p1-20p5nm_logne{log_ne:.1f}.html'

    fig = make_subplots(
        rows=2,
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.08,
        subplot_titles=[
            f'T = 1 MK, log₁₀ nₑ = {log_ne:.1f}',
            f'T = 10 MK, log₁₀ nₑ = {log_ne:.1f}',
        ],
    )

    for i, T_label in enumerate(('1 MK', '10 MK'), start=1):
        for ion in ion_list:
            s = spectra[log_ne][T_label][ion]
            wvl_nm = s.Spectrum['wavelength'] / 10.0  # Å → nm
            intensity = s.Spectrum['intensity']
            fig.add_trace(
                go.Scatter(
                    x=wvl_nm,
                    y=intensity,
                    mode='lines',
                    name=ion_labels[ion],
                    line=dict(color=ion_colors[ion]),
                    legendgroup=ion,
                    showlegend=(i == 1),
                ),
                row=i,
                col=1,
            )
        for w_nm in fe13_lines_nm:
            fig.add_vline(
                x=w_nm,
                line_dash='dash',
                line_color='gray',
                opacity=0.7,
                row=i,
                col=1,
                annotation_text=f'{w_nm:.4f} nm' if abs(w_nm - 20.2044) < 1e-6 else f'{w_nm:.3f} nm',
                annotation_position='top',
            )

    fig.update_xaxes(title_text='Wavelength (nm)', row=2, col=1)
    fig.update_yaxes(title_text='Intensity', row=1, col=1)
    fig.update_yaxes(title_text='Intensity', row=2, col=1)
    fig.update_layout(
        title=(
            'CHIANTI Fe XI / XII / XIII line spectra near 20.2044 / 20.381 nm<br>'
            f'<sup>log₁₀ nₑ = {log_ne:.1f}</sup>'
        ),
        template='plotly_white',
        height=800,
        legend_title_text='Ion',
    )

    fig.write_html(out_path)
    print(f'Wrote {out_path}')
