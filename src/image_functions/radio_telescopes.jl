#=
Telescope presets for `mock_radio_observation`.
LOFAR and MeerKAT noise values are measured image rms. SKA noise values are thermal noise from the
SKAO sensitivity calculator (v12, 8 h, robust 0, 30% fractional bandwidth, Dec -27° for Low, 45° elevation for Mid)
and exclude confusion noise.
`D_min` is the shortest baseline used for imaging; for MeerKAT and SKA the physical shortest baseline,
which overestimates the recoverable scale of core-sparse arrays.
=#

"""
LOFAR HBA at 144 MHz with a 60" beam, as used for Coma in Böss et al. (2024).
`D_min` = 100 m is the LoTSS-DR2 inner uv-cut; σ_rms of the 60" Coma image.
"""
const LOFAR_HBA_Coma = RadioTelescope(name="LOFAR HBA, Coma 60\"", ν=144.0e6, D_min=100.0, D_max=121.0e3,
                                      θ_beam=1.0, σ_rms=0.4, θ_PB=237.6,
                                      reference="Shimwell+2022 (2202.11733) Sect. 2; Bonafede+2022 (2203.01958) Tab. 2; Shimwell+2017 (1611.02700)")

"""
LOFAR HBA LoTSS-DR2 at 144 MHz, full resolution of 6". Median rms, 100 m inner uv-cut.
"""
const LOFAR_HBA_LoTSS_6 = RadioTelescope(name="LOFAR HBA, LoTSS-DR2 6\"", ν=144.0e6, D_min=100.0, D_max=121.0e3,
                                         θ_beam=6.0/60, σ_rms=0.083, θ_PB=237.6,
                                         reference="Shimwell+2022 (2202.11733); van Haarlem+2013 (1305.3550) Tab. 1")

"""
LOFAR HBA at 144 MHz, LoTSS-like 20" cluster image with the standard 80λ inner uv-cut.
"""
const LOFAR_HBA_LoTSS_20 = RadioTelescope(name="LOFAR HBA, LoTSS-like 20\"", ν=144.0e6, D_min=80 * c_light * 1.e-2 / 144.0e6,
                                          D_max=121.0e3, θ_beam=20.0/60, σ_rms=0.15, θ_PB=237.6,
                                          reference="Bonafede+2022 (2203.01958) Sect. 3.1, Tab. 2; van Weeren+2021 (2011.02387) Tab. 1")

"""
LOFAR LBA LoLSS-DR1 at 54 MHz, 15" resolution. Median rms, 30λ inner uv-cut of the LiLF pipeline.
"""
const LOFAR_LBA_LoLSS_15 = RadioTelescope(name="LOFAR LBA, LoLSS-DR1 15\"", ν=54.0e6, D_min=30 * c_light * 1.e-2 / 54.0e6,
                                          D_max=100.0e3, θ_beam=15.0/60, σ_rms=1.6, θ_PB=228.0,
                                          reference="de Gasperin+2023 (2301.12724); de Gasperin+2021 (2102.09238)")

"""
MeerKAT L band at 1.28 GHz, MGCLS full resolution of 8".
The MGCLS images are fully sensitive to structures up to ~10', below 0.6 λ / 29 m = 16.6'.
"""
const MeerKAT_L_MGCLS_8 = RadioTelescope(name="MeerKAT L, MGCLS 8\"", ν=1.284e9, D_min=29.0, D_max=7.7e3,
                                         θ_beam=8.0/60, σ_rms=0.004, θ_PB=67.0,
                                         reference="Knowles+2022 (2111.05673); Jonas+2016 (PoS MeerKAT2016 001); Mauch+2020 (1912.06212) Eq. 4")

"""
MeerKAT L band at 1.28 GHz, 15" resolution, 8 h on source.
"""
const MeerKAT_L_15 = RadioTelescope(name="MeerKAT L, 15\"", ν=1.284e9, D_min=29.0, D_max=7.7e3,
                                    θ_beam=15.0/60, σ_rms=0.0058, θ_PB=67.0,
                                    reference="Botteon+2024 (2406.18983); Mauch+2020 (1912.06212) Eq. 4")

"""
MeerKAT UHF band at 816 MHz, 16" resolution, 8 h on source.
"""
const MeerKAT_UHF_16 = RadioTelescope(name="MeerKAT UHF, 16\"", ν=816.0e6, D_min=29.0, D_max=7.7e3,
                                      θ_beam=16.0/60, σ_rms=0.0083, θ_PB=106.0,
                                      reference="Botteon+2024 (2406.18983); Mauch+2020 (1912.06212) Eq. 4")

"""
SKA-Low AA* at 150 MHz, ~10" resolution, 8 h thermal noise. Confusion noise at this beam is ~18 μJy/beam.
`D_min` = 38 m is the station diameter, a lower bound on the shortest baseline.
"""
const SKA_Low_AAstar_10 = RadioTelescope(name="SKA-Low AA*, 10\"", ν=150.0e6, D_min=38.0, D_max=73.4e3,
                                         θ_beam=10.0/60, σ_rms=0.0082, θ_PB=180.6,
                                         reference="SKAO-TEL-0002299 rev 05 Tab. 1; SKAO sensitivity calculator v12")

"""
SKA-Low AA4 at 150 MHz, ~10" resolution, 8 h thermal noise. Confusion noise at this beam is ~18 μJy/beam.
`D_min` = 38 m is the station diameter, a lower bound on the shortest baseline.
"""
const SKA_Low_AA4_10 = RadioTelescope(name="SKA-Low AA4, 10\"", ν=150.0e6, D_min=38.0, D_max=73.4e3,
                                      θ_beam=10.0/60, σ_rms=0.0048, θ_PB=180.6,
                                      reference="SKAO-TEL-0002299 rev 05 Tab. 1; Braun+2019 (1912.12699); SKAO sensitivity calculator v12")

"""
SKA-Mid AA4 Band 1 at 700 MHz, tapered to 38", 8 h thermal noise. Confusion noise at this beam is ~72 μJy/beam.
`D_min` = 29 m is the shortest MeerKAT baseline.
"""
const SKA_Mid_AA4_B1_38 = RadioTelescope(name="SKA-Mid AA4 Band 1, 38\"", ν=700.0e6, D_min=29.0, D_max=159.6e3,
                                         θ_beam=38.0/60, σ_rms=0.0018, θ_PB=112.8,
                                         reference="SKAO-TEL-0002299 rev 05 Tab. 1; SKAO sensitivity calculator v12")

"""
SKA-Mid AA4 Band 2 at 1.4 GHz, tapered to 19", 8 h thermal noise. Confusion noise at this beam is ~14 μJy/beam.
`D_min` = 29 m is the shortest MeerKAT baseline.
"""
const SKA_Mid_AA4_B2_19 = RadioTelescope(name="SKA-Mid AA4 Band 2, 19\"", ν=1.4e9, D_min=29.0, D_max=159.6e3,
                                         θ_beam=19.0/60, σ_rms=0.0007, θ_PB=56.6,
                                         reference="SKAO-TEL-0002299 rev 05 Tab. 1; SKAO sensitivity calculator v12")

"""
All telescope presets.
"""
const radio_telescope_presets = (LOFAR_HBA_Coma, LOFAR_HBA_LoTSS_6, LOFAR_HBA_LoTSS_20, LOFAR_LBA_LoLSS_15,
                                 MeerKAT_L_MGCLS_8, MeerKAT_L_15, MeerKAT_UHF_16,
                                 SKA_Low_AAstar_10, SKA_Low_AA4_10, SKA_Mid_AA4_B1_38, SKA_Mid_AA4_B2_19)
