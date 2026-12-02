# %% 0. Setup

import shutil
import sys
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path[:0] = [str(REPO / "main"), str(REPO / "UVP_toolbox_Python")]

import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt

import auv_data
import auv_plots
from uvp_toolbox.create_samples import create_samples
from uvp_toolbox.figure_layout import figure_path
from uvp_toolbox import __version__
from uvp_toolbox.prompts import TkPrompter

print(f"AUV-UVP6 pipeline v{__version__}")

# Name and serial number of the AUV (letters, digits, _): starts the netCDF and figure names, names the
# meta/auv_meta_<name> folder and is written to the sample file, e.g. "ALR004"
VEHICLE_NAMESN = "ALR004"
# Name and identifier of the cruise, written to the sample file, e.g. "DY180Biocarbon1"
CRUISE_NAMEID = "DY180Biocarbon1"
# Ship of the cruise, written to the "ship" column of the sample file, e.g. "Discovery";
# None or "" writes the AUV name and serial number instead
SHIP_NAME = "Discovery"
# AUV data: "ALR" = folders of ALR CTD (.log) and NAV (.csv) files;
# "CSV" = simple CSV files of any AUV (columns time, pressure or depth, pitch,
# latitude, longitude; see auv_data.load_simple_csv)
AUV_DATA_FORMAT = "ALR"
OUTPUT_DIR = None # Output for figures; set here to skip prompts asking for figure directory
# Phase detection thresholds, used by the detection and shown on its figure;
# any other auv_data.detect_profiles parameter can be added here
PHASE_DETECTION = dict(gradient_thresholds=[0.05, -0.05],
                       cust_gradient_thresholds=[0.005, -0.005])
# Sample file 'integrationtime': depth bin (m) of the depth-integrated samples
# (d, u, x) and time bin (s) of the time-integrated samples (t, s)
DEPTH_INTEGRATION = 5
TIME_INTEGRATION = 3600
# Folders that UVPapp creates in a new project (Project > Create New Project), checked in cell 3:
# the pipeline does not create them
UVP_PROJECT_DIRS = ("calibration", "config", "CTDdata", "doc", "ecodata",
                    "livecamera", "log", "meta", "raw")

prompter = TkPrompter()
# ==========
# %% 1. Load and parse the AUV data (ALR CTD and NAV files, or simple CSV files)
# ==========
if AUV_DATA_FORMAT == "CSV":
    from tkinter import filedialog
    csv_files = filedialog.askopenfilenames(title="Select the CSV file(s) of the AUV",
                                            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")])
    assert csv_files, "cancelled"
else:
    ctd_dir = prompter.choose_directory(
        "Select the ALR CTD files folder")
    assert ctd_dir is not None, "cancelled"

    nav_dir = prompter.choose_directory(
        "Select the ALR NAV files folder")
    assert nav_dir is not None, "cancelled"

if OUTPUT_DIR is None:
    out_dir = prompter.choose_directory("Select the figures folder")
    assert out_dir is not None, "cancelled"
else:
    out_dir = OUTPUT_DIR
out_dir = Path(out_dir)
out_dir.mkdir(parents=True, exist_ok=True)

if AUV_DATA_FORMAT == "CSV":
    csv_files = sorted(csv_files)
    print(f"{len(csv_files)} CSV file(s)")
    big_df = auv_data.load_simple_csv(csv_files, verbose=True)
else:
    ctd_files = sorted(auv_data.list_data_files(ctd_dir,"*.log"))
    nav_files = sorted(auv_data.list_data_files(nav_dir,"*.csv"))
    print(f"{len(ctd_files)} CTD log(s), {len(nav_files)} nav file(s)")

    big_df = auv_data.load_alr_files(ctd_files,
                                     nav_files,
                                     verbose=True)
big_df.write_parquet(REPO / "_cache_big_df.parquet")

# ==========
# %% 2. Identify the AUV phases (profiles, transects, transitions)
# ==========
df, profiles_df = auv_data.detect_profiles(big_df, **PHASE_DETECTION)
df = auv_data.attach_profiles(df, profiles_df)

fig, _ = auv_plots.plot_phase_detection(profiles_df, **PHASE_DETECTION, show=False)
fig.savefig(figure_path(out_dir, "phase_detection", vehicle=VEHICLE_NAMESN), dpi=150)
plt.show()

fig, _ = auv_plots.plot_phase_sectioning(df, show=False)
fig.savefig(figure_path(out_dir, "phase_sectioning", vehicle=VEHICLE_NAMESN), dpi=150)
plt.show()

auv_plots.check_phases(df)  # prints the phase durations and any warning

# ==========
# %% 3. Generate one netCDF file per AUV phase
# ==========
project = prompter.choose_directory("Select the UVP6 project folder")
assert project is not None, "cancelled"
project = Path(project)

# A complete UVPapp project is expected (as ALR4_demo): its folders are not created here
missing = [d for d in UVP_PROJECT_DIRS if not (project / d).is_dir()]
assert not missing, f"Not a complete UVPapp project, missing folder(s): {', '.join(missing)}"

# The phase netCDFs go to meta/, next to the sample file: raw, config and meta
# are the folders kept and backed up for a UVP project
meta_dir = project / "meta" / auv_data.meta_folder_name(VEHICLE_NAMESN)
meta_dir.mkdir(exist_ok=True)

cruise_info = project / "config" / "cruise_info.txt"
if not cruise_info.exists():
    cruise_info.write_text(f"UVP project cruise info \n\
                           name: {CRUISE_NAMEID}\n",
                           encoding="latin-1")

# netCDFs of a previous run are moved to archives/, as cell 4 reads every .nc of meta_dir
old_nc = sorted(meta_dir.glob("*.nc"))
if old_nc:
    archive = meta_dir / "archives" / datetime.now().strftime("%Y%m%d-%H%M%S")
    archive.mkdir(parents=True)
    for f in old_nc:
        shutil.move(str(f), str(archive / f.name))
    print(f"Moved {len(old_nc)} netCDF(s) of the previous run to {archive}")

written = auv_data.export_auv_netcdf(
    df,
    vehicle_name=VEHICLE_NAMESN,
    output_dir=str(meta_dir),
    max_files=None,
)

print(f"Written {len(written)} phase netCDF(s) to {meta_dir}")

# ==========
# %% 4. Generate the UVPapp sample file (header file)
# ==========
sample_file = create_samples(project,
                             cruise=CRUISE_NAMEID,
                             ship=SHIP_NAME,
                             plots_dir=out_dir,
                             depth_integration=DEPTH_INTEGRATION,
                             time_integration=TIME_INTEGRATION,
                             prompter=prompter,
                             assume_yes=False)
print(sample_file.read_text(encoding="cp1252"))
