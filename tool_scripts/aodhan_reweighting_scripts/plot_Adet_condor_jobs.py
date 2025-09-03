print("importing...")
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import mplhep

mplhep.style.use("LHCb2")
plt.style.use("seaborn-v0_8-muted")

parser = argparse.ArgumentParser()
parser.add_argument(
    "--parent-directory-location",
    type=str,
    required=True,
)
args = parser.parse_args()

output_directory = Path(args.output_directory)
output_directory.mkdir(parents=True, exist_ok=args.overwrite)


kpipi_errors = []
kspi_errors = []
total = []
labels = []

for NT in [100, 500]:
    for LR in [0.3, 0.1, 0.01]:
        for MD in [3, 4, 5, 6, 7, 8]:
            sub_directory = f"{args.parent_directory_location}/{NT}/{LR}/{MD}/"
            print(f"reading {sub_directory}...")

            label = f"{NT}, {MD}, {LR}"

            kpipi_error = 0
            kspi_error = 0

            kpipi_output = f"{sub_directory}/kpipi/output_kpipi.txt"
            if Path(kpipi_output).exists():
                with open(kpipi_output) as f:
                    for l in f:
                        line = l.strip()
                        if "asym" not in line:
                            continue
                        equals = line.find("=")
                        plus_or_minus = line.find("+/-")
                        kpipi_error = float(line[plus_or_minus + 3 :])
            else:
                continue

            kspi_output = f"{sub_directory}/kspi/output_kspi.txt"
            if Path(kspi_output).exists():
                with open(kspi_output) as f:
                    for l in f:
                        line = l.strip()
                        if "asym" not in line:
                            continue
                        equals = line.find("=")
                        plus_or_minus = line.find("+/-")
                        kspi_error = float(line[plus_or_minus + 3 :])
            else:
                continue

            labels.append(label)
            kpipi_errors.append(kpipi_error)
            kspi_errors.append(kspi_error)
            total.append(np.sqrt(np.power(kpipi_error, 2) + np.power(kspi_error, 2)))


print("plotting...")
fig, ax = plt.subplots()

x = [i for i in range(len(labels))]

ax.plot(x, kpipi_errors, color="r", linewidth=0, marker="X", label=r"$K\pi\pi$")
ax.plot(x, kspi_errors, color="b", linewidth=0, marker="P", label=r"$K_{S}^{0}\pi$")
ax.plot(x, total, color="k", linewidth=0, marker=".", label="Total")

ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=90)

ax.set_xlabel("Configuration [NTs, MD, LR]")
ax.set_ylabel(r"$A_{det}$ uncertainty [\%]")

ax.set_ylim(0, 0.5)

ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=3)

plt.savefig(f"{output_directory}/job_uncertainties.pdf", bbox_inches="tight")
