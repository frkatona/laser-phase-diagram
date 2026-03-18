import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

# Master phase-diagram dataset assembled from the uploaded papers and prior derivations.
# Values are representative "working" conditions, using directly reported numbers where possible
# and conservative derived estimates where the papers did not report a parameter explicitly.

data = [
    {
        "study": "Konstantinou 2020\nTPP SiOC",
        "x_dwell_s": 1.0e-13,   # 100 fs pulse duration
        "y_irr_w_cm2": 3.95e12, # reported peak intensity
        "thickness_um": 200,    # printed structure scale upper bound
    },
    {
        "study": "Nakajima 2018\nfs PDMS→SiC",
        "x_dwell_s": 8.0e-4,    # effective spot transit time at 2 mm/s over 1.6 um spot
        "y_irr_w_cm2": 6.2e11,  # reported peak intensity
        "thickness_um": 100,    # surface-structured layer scale (representative)
    },
    {
        "study": "Ligon 2019\nUV pulsed crosslink",
        "x_dwell_s": 1.0e-7,    # representative ns pulse timescale / thermo-photochemical regime
        "y_irr_w_cm2": 4.6e5,   # derived from 90 mW, 5 um spot
        "thickness_um": 1000,   # stable green body thickness
    },
    {
        "study": "Anas 2022\nCO2 PCS→LISiC",
        "x_dwell_s": 7.5e-4,    # representative ~150 um spot / 200 mm/s
        "y_irr_w_cm2": 5.0e5,   # order-of-magnitude estimate from discussion
        "thickness_um": 200,    # dense coating thickness after cycles
    },
    {
        "study": "Colombo 2001\nPCS thin film",
        "x_dwell_s": 5.0e-3,    # representative pulse duration
        "y_irr_w_cm2": 2.0e4,   # derived in earlier extraction
        "thickness_um": 0.7,    # green film thickness
    },
    {
        "study": "Tangermann 2016\ncw coating pyrolysis",
        "x_dwell_s": 2.9e-3,    # derived dwell time
        "y_irr_w_cm2": 6.0e5,   # representative within reported/derived range
        "thickness_um": 20,     # final ceramic thickness
    },
    {
        "study": "Horcher 2024\nmelt-pool composite",
        "x_dwell_s": 4.0e-3,    # derived dwell time
        "y_irr_w_cm2": 8.0e5,   # derived irradiance
        "thickness_um": 20,     # final ceramic thickness
    },
    {
        "study": "Peters 2023\nSLRS powder bed",
        "x_dwell_s": 4.5e-1,    # representative at 4 W / 750 um / 1.67 mm s^-1
        "y_irr_w_cm2": 9.0e3,   # representative range midpoint-ish
        "thickness_um": 200,    # reaction depth scale
    },
    {
        "study": "Kimura 2023\nbulk alumina",
        "x_dwell_s": 6.0e1,     # 60 s full-area exposure
        "y_irr_w_cm2": 3.18e2,  # sustained-sintering threshold regime
        "thickness_um": 1000,   # pellet thickness ~1 mm
    },
    {
        "study": "Okoroanyanwu 2021\nflash photothermal",
        "x_dwell_s": 1.0e-3,    # 1000 us pulse duration
        "y_irr_w_cm2": 9.3e3,   # reported peak power density for pyrolysis pulses
        "thickness_um": 8,      # film thickness upper bound
    },
]

df = pd.DataFrame(data)

# Bubble sizes based on thickness scale
sizes = 40 + 35*np.sqrt(df["thickness_um"].values)

fig, ax = plt.subplots(figsize=(12, 8))
scatter = ax.scatter(df["x_dwell_s"], df["y_irr_w_cm2"], s=sizes, alpha=0.8)

# annotate
for _, row in df.iterrows():
    ax.annotate(
        row["study"],
        (row["x_dwell_s"], row["y_irr_w_cm2"]),
        xytext=(6, 6),
        textcoords="offset points",
        fontsize=9
    )

ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("Characteristic dwell / interaction time (s)")
ax.set_ylabel("Peak irradiance or peak intensity (W/cm²)")
ax.set_title("Master phase diagram for laser/photothermal ceramic processing\nBubble size scales with characteristic processed thickness")
ax.grid(True, which="both", alpha=0.3)

# Add light regime-guide text boxes
ax.text(1e-12, 2e6, "Nonlinear\nphotochemistry", fontsize=9)
ax.text(5e-7, 2e4, "UV/photo-\nthermochemical\ncrosslinking", fontsize=9)
ax.text(8e-4, 2e4, "Flash / raster\npyrolysis", fontsize=9)
ax.text(1e-3, 8e5, "cw / melt-pool\nceramization", fontsize=9)
ax.text(2e-1, 1.5e3, "Volumetric\nsintering", fontsize=9)

png_path = "master_phase_diagram_pdc.png"
fig.tight_layout()
fig.savefig(png_path, dpi=220, bbox_inches="tight")
plt.close(fig)

csv_path = "master_phase_diagram_pdc_data.csv"
df.to_csv(csv_path, index=False)

print(f"Saved: {png_path}")
print(f"Saved: {csv_path}")