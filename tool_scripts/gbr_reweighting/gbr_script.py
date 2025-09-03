# %matplotlib inline

print("Importing...\n")
import uproot
import numpy
from hep_ml import reweight
from matplotlib import pyplot as plt
from sklearn.model_selection import train_test_split
import matplotlib.colors as mcolors
from hep_ml.metrics_utils import ks_2samp_weighted
import argparse

print("Finished imports")

parser = argparse.ArgumentParser()
parser.add_argument(
    "--random-branch",
    type=int,
    required=False,
    # default = 0,
    nargs="?",
    help="The branch number for the random resampling distribution (0-99 usually)",
)
args = parser.parse_args()


def draw_distributions(
    mc, data, gbr_weights, data_weights, hist_settings, plot_dir, columns, labels
):
    ones = numpy.ones(len(mc), dtype="float")
    label_size = 50
    leg_size = 40
    tick_size = 35
    for i in range(len(columns)):
        column = columns[i]
        fig = plt.figure(figsize=[15, 15])
        xlim = numpy.percentile(numpy.hstack([data[column]]), [0.01, 99.99])
        plt.hist(
            mc[column], weights=ones, label="Unweighted MC", range=xlim, **hist_settings
        )
        plt.hist(
            mc[column],
            weights=gbr_weights,
            label="Reweighted MC",
            range=xlim,
            **hist_settings,
        )
        plt.hist(
            data[column],
            weights=data_weights,
            **hist_settings,
            label="Back. Sub. Data",
            range=xlim,
        )
        plt.title("")
        plt.xlabel(r"{0} {1}".format(xlabels[i], units[column]), fontsize=label_size)
        plt.ylabel("log(a.u.)", fontsize=label_size)
        plt.yscale('log', nonpositive='clip')
        plt.xticks(fontsize=tick_size)
        plt.yticks(fontsize=tick_size)
        plt.legend(fontsize=leg_size)
        # plt.show()
        fig.savefig(
            "{0}{1}_reweighted_1d_dists.pdf".format(plot_dir, column),
            bbox_inches="tight",
        )
        plt.close()


def draw_2d_mc_distribution(
    mc, gbr_weights, data_volume, hist_settings, plot_dir, columns, xlabels
):
    ones = numpy.ones(len(gbr_weights), dtype="float")
    weightings = [ones, gbr_weights]
    labels = ["Unweighted MC", "GB Reweighted MC"]
    filenames = [
        "{0}pt_eta_unweighted_2d_mc_dists.pdf".format(plot_dir),
        "{0}pt_eta_reweighted_2d_mc_dists.pdf".format(plot_dir),
    ]

    label_size = 50
    tick_size = 35

    for i in range(2):
        hist, xedges, yedges, _ = plt.hist2d(
            mc[columns[0]],
            mc[columns[1]],
            range=[[0, 32500], [2.0, 4.5]],
            weights=weightings[i],
            label=labels[i],
            **hist_settings,
        )
        plt.clf()
        plt.close()

        mc_volume = numpy.sum(
            hist * numpy.diff(xedges).reshape(-1, 1) * numpy.diff(yedges).reshape(1, -1)
        )
        # print("Data and MC volumes: {}, {}\n".format(data_volume, mc_volume))
        scale_factor = (1.0 * data_volume) / mc_volume

        fig = plt.figure(figsize=[15, 15])
        hist, xedges, yedges, im = plt.hist2d(
            mc[columns[0]],
            mc[columns[1]],
            range=[[0, 32500], [2.0, 4.5]],
            weights=weightings[i] * scale_factor,
            label=labels[i],
            norm=mcolors.LogNorm(1e-8, 0.00013, True),
            **hist_settings,
        )
        plt.axis([0, 32500, 2.0, 4.5])
        # plt.title(labels[i] + " " + columns[0] + " vs. " + columns[1])
        plt.xlabel(
            r"{0} {1}".format(xlabels[0], units[columns[0]]), fontsize=label_size
        )
        plt.ylabel(
            r"{0} {1}".format(xlabels[1], units[columns[1]]), fontsize=label_size
        )
        plt.xticks(fontsize=tick_size - 5)
        plt.yticks(fontsize=tick_size)

        colorbar = fig.colorbar(im)
        colorbar.set_label("log(a.u.)", fontsize=label_size)
        colorbar.ax.tick_params(labelsize=tick_size)
        # plt.show()
        fig.savefig(filenames[i], bbox_inches="tight")
        print("Saving {}\n".format(filenames[i]))
        plt.close()


def draw_2d_data_distribution(
    data, new_data_weights, hist_settings, plot_dir, columns, xlabels
):
    label_size = 50
    tick_size = 35

    fig = plt.figure(figsize=[15, 15])
    hist, xedges, yedges, im = plt.hist2d(
        data[columns[0]],
        data[columns[1]],
        weights=new_data_weights,
        range=[[0, 32500], [2.0, 4.5]],
        label="sWeighted Data",
        norm=mcolors.LogNorm(1e-8, 0.00013, True),
        **hist_settings,
    )
    plt.axis([0, 32500, 2.0, 4.5])
    # plt.title("sWeighted Data " + columns[0] + " vs. " + columns[1])
    plt.xlabel(r"{0} {1}".format(xlabels[0], units[columns[0]]), fontsize=label_size)
    plt.ylabel(r"{0} {1}".format(xlabels[1], units[columns[1]]), fontsize=label_size)
    plt.xticks(fontsize=tick_size - 5)
    plt.yticks(fontsize=tick_size)
    colorbar = fig.colorbar(im)
    colorbar.set_label("log(a.u.)", fontsize=label_size)
    colorbar.ax.tick_params(labelsize=tick_size)
    # plt.show()
    fig.savefig(
        "{}pt_eta_sweighted_2d_data_dists.pdf".format(plot_dir), bbox_inches="tight"
    )
    print("Saving {}pt_eta_sweighted_2d_data_dists.pdf\n".format(plot_dir))
    plt.close()

    return numpy.sum(
        hist * numpy.diff(xedges).reshape(-1, 1) * numpy.diff(yedges).reshape(1, -1)
    )


def check_ks_of_expression(
    expression, mc_test, data_test, mc_weights_test, data_weights_test=numpy.ones(1)
):
    col_mc = mc_test.eval(expression, engine="python")
    col_data = data_test.eval(expression, engine="python")
    if len(data_weights_test) == 1:
        data_weights_test = numpy.ones(len(data_test), dtype="float")
    print(
        expression + " KS:",
        ks_2samp_weighted(
            col_mc, col_data, weights1=mc_weights_test, weights2=data_weights_test
        ),
    )


def plot_weight_distributions(w_train, w_test, max_weight=10):
    plt.figure(figsize=(12, 6))

    plt.subplot(1, 2, 1)
    plt.hist(w_train, bins=100, range=(0, max_weight), alpha=0.7, label="Train")
    plt.hist(w_test, bins=100, range=(0, max_weight), alpha=0.7, label="Test")
    plt.xlabel("Reweighting Weight")
    plt.ylabel("Count")
    plt.legend()
    plt.title("Weight Distribution")

    plt.subplot(1, 2, 2)
    plt.hist(numpy.log10(w_train + 1e-6), bins=100, alpha=0.7, label="Train")
    plt.hist(numpy.log10(w_test + 1e-6), bins=100, alpha=0.7, label="Test")
    plt.xlabel("log10(Weight)")
    plt.ylabel("Count")
    plt.legend()
    plt.title("Log-Weight Distribution")

    plt.tight_layout()
    plt.show()
    plt.savefig(f"{plot_dir}weight_distributions.pdf")
    plt.close()


def plot_ratio(data, mc, mc_weights, data_weights, column, plot_dir, bins=50):
    fig = plt.figure(figsize=(10, 6))
    counts_data, edges = numpy.histogram(
        data[column], weights=data_weights, bins=bins, density=True
    )
    counts_mc, _ = numpy.histogram(
        mc[column], weights=mc_weights, bins=edges, density=True
    )
    ratio = counts_data / (counts_mc + (1e-10))
    plt.step(edges[:-1], ratio, where="post", label=f"Data/MC ({column})")
    plt.axhline(1.0, color="red", linestyle="--", label="Ideal Agreement")
    plt.xlabel(column)
    plt.ylabel("Data / MC")
    plt.legend()
    plt.show()
    fig.savefig(f"{plot_dir}ratio_{column}_testset.pdf")
    plt.close()


if __name__ == "__main__":
    columns = ["B0_PT", "B0_ETA"]
    xlabels = ["$p_{\mathrm{T}}(B^0)$", "$\eta(B^0)$"]

    mc_systematic = False
    all_or_split = False

    # mc_columns = columns
    data_columns = ["B0_PT", "B0_ETA", "B0_SWEIGHT"]
    plot_dir = (
        "/afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab/" "saved_plots/"
    )

    units = {"B0_PT": "(MeV)", "B0_ETA": "", "B0_SWEIGHT": "No Units"}
    years = ["2011", "2012", "2015", "2016", "2017", "2018"]
    # years = ["2017"]
    polarities = ["MagUp", "MagDown"]
    directory = (
        "/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files" "/split_mc_rd_data/"
    )
    tree = "TupleB02DsD_Ds2kkpi_D2kpipi/DecayTree"

    num_files = len(years) * len(polarities)

    mc_files = ["" for i in range(num_files)]
    data_files = ["" for i in range(num_files)]

    for i in range(len(years)):
        for j in range(0, len(polarities)):
            mc_files[
                i * len(polarities) + j
            ] = directory + "B2DD_{0}_MC_{1}_OutputFile_Preselected.root".format(
                polarities[j], years[i]
            )
            data_files[
                i * len(polarities) + j
            ] = directory + "B2DD_{0}_RD_{1}_OutputFile_Preselected.root".format(
                polarities[j], years[i]
            )

    # -------------- For all datasets ------------------ #
    if all_or_split:
        print("\nAcross all datasets:\n")
        mc = uproot.concatenate(mc_files, columns, library="pd")
        if args.random_branch is not None:
            cb_vals = uproot.concatenate(mc_files, [cb_column], library="pd")
            filter_array = cb_vals[cb_column] > 0
            mc = mc[filter_array]
        data = uproot.concatenate(data_files, columns, library="pd")
        data_sweights = uproot.concatenate(data_files, ["B0_SWEIGHT"], library="pd")
        data_weights = numpy.array(data_sweights["B0_SWEIGHT"])
        # data_weights = numpy.ones(len(data))

        mc_weights = numpy.ones(len(mc))

        print(f"Length of data and MC: {len(data)}, {len(mc)}\n")

        one_dim_hist_settings = {
            "bins": 150,
            "density": True,
            "alpha": 0.5,
            "histtype": "stepfilled",
            "edgecolor": "black",
        }
        two_dim_hist_settings = {"bins": 150, "density": True, "alpha": 0.7}

        reweighter_base = reweight.GBReweighter(
            n_estimators=50,
            learning_rate=0.1,
            max_depth=3,
            min_samples_leaf=1000,
            gb_args={"subsample": 0.4},
        )

        reweighter = reweight.FoldingReweighter(reweighter_base, n_folds=2)

        reweighter.fit(mc, data, original_weight=mc_weights, target_weight=data_weights)

        gbr_weights_general = reweighter.predict_weights(mc)
        # title5 = "GB Reweighted Total MC and Data"

        print("MC size: {0}, Data size: {1}\n".format(len(mc), len(data)))

        print("Unweighted MC:\n")
        check_ks_of_expression("B0_PT", mc, data, mc_weights, data_weights)
        check_ks_of_expression("B0_ETA", mc, data, mc_weights, data_weights)
        print("GBR Weighted MC:\n")
        check_ks_of_expression("B0_PT", mc, data, gbr_weights_general, data_weights)
        check_ks_of_expression("B0_ETA", mc, data, gbr_weights_general, data_weights)

        # title1 = "Unweighted, Total MC and Data"
        # print("KS for {}".format(title1))

        draw_distributions(
            mc,
            data,
            gbr_weights_general,
            data_weights,
            one_dim_hist_settings,
            plot_dir,
            columns,
            xlabels,
        )
        data_volume = draw_2d_data_distribution(
            data, data_weights, two_dim_hist_settings, plot_dir, columns, xlabels
        )
        draw_2d_mc_distribution(
            mc,
            gbr_weights_general,
            data_volume,
            two_dim_hist_settings,
            plot_dir,
            columns,
            xlabels,
        )
        check_ks_of_expression("B0_PT", mc, data, mc_weights)
        check_ks_of_expression("B0_ETA", mc, data, mc_weights)

        # Overfitting check
        mc_train, mc_test = train_test_split(mc, test_size=0.2, random_state=42)
        data_train, data_test = train_test_split(data, test_size=0.2, random_state=42)
        data_weights_train = data_weights[data_train.index]
        data_weights_test = data_weights[data_test.index]

        # Train on 80% training set
        reweighter_base = reweight.GBReweighter(
            n_estimators=30,
            learning_rate=0.05,
            max_depth=2,
            min_samples_leaf=2000,
            gb_args={"subsample": 0.4},
        )
        reweighter = reweight.FoldingReweighter(reweighter_base, n_folds=2)
        reweighter.fit(
            mc_train,
            data_train,
            original_weight=numpy.ones(len(mc_train)),
            target_weight=data_weights_train,
        )

        # Predict weights
        gbr_weights_train = reweighter.predict_weights(mc_train)
        gbr_weights_test = reweighter.predict_weights(mc_test)

        # Plot weight distributions
        plot_weight_distributions(gbr_weights_train, gbr_weights_test)

        print("\n=== Training Set ===")
        check_ks_of_expression(
            "B0_PT", mc_train, data_train, gbr_weights_train, data_weights_train
        )
        check_ks_of_expression(
            "B0_ETA", mc_train, data_train, gbr_weights_train, data_weights_train
        )

        print("\n=== Test Set (UNSEEN) ===")
        check_ks_of_expression(
            "B0_PT", mc_test, data_test, gbr_weights_test, data_weights_test
        )
        check_ks_of_expression(
            "B0_ETA", mc_test, data_test, gbr_weights_test, data_weights_test
        )
        plot_ratio(
            data_test, mc_test, gbr_weights_test, data_weights_test, "B0_PT", plot_dir
        )
        plot_ratio(
            data_test, mc_test, gbr_weights_test, data_weights_test, "B0_ETA", plot_dir
        )

    else:
        # -------------- For split datasets ------------------ #
        print("\nAcross split datasets:\n")
        for i in range(len(mc_files)):
            reweighted_path = mc_files[i]
            reweighted_path = reweighted_path.replace(".root", "")
            reweighted_path += "_Reweighted.root"
            full_mc = uproot.concatenate(mc_files[i], library="pd")
            num_branches = 1
            if mc_systematic:
                num_branches = 100

            for j in range(num_branches):
                print(
                    "\nReweighting MC using the following files:\n{0}\n{1}\n".format(
                        mc_files[i], data_files[i]
                    )
                )
                mc_temp = uproot.concatenate(mc_files[i], columns, library="pd")
                mc_weights_temp = numpy.ones(len(mc_temp))
                data_temp = uproot.concatenate(data_files[i], columns, library="pd")
                data_sweights_temp = uproot.concatenate(
                    data_files[i], ["B0_SWEIGHT"], library="pd"
                )
                gbr_string = "gbr_weight"
                cb_column = "p3_ID_CB{}".format(j + 1)
                if mc_systematic:
                    gbr_string += "{}".format(j + 1)
                    print(
                        "Resampling data with branch {} before reweighting, "
                        "and naming weights {}.\n".format(cb_column, gbr_string)
                    )
                    cb_vals_temp = uproot.concatenate(
                        data_files[i], [cb_column], library="pd"
                    )
                    filter_array = cb_vals_temp[cb_column] > 0
                    data_temp = data_temp[filter_array]
                    data_sweights_temp = data_sweights_temp[filter_array]

                data_weights_temp = numpy.array(data_sweights_temp["B0_SWEIGHT"])

                # from sklearn.model_selection import train_test_split

                # divide original samples into training ant test parts
                # mc_train, mc_test = train_test_split(mc)

                # divide target samples into training ant test parts
                # data_train, data_test = train_test_split(data)

                # mc_weights_train = numpy.ones(len(mc_train))
                # mc_weights_test = numpy.ones(len(mc_test))

                # hist_settings = {'bins': 150, 'density': True, 'alpha': 0.7}

                print(
                    "MC size: {0}, Data size: {1}\n".format(
                        len(mc_temp), len(data_temp)
                    )
                )
                # print("MC train size: {0}, Data train size: {1}\n".format(len(mc_train),
                # len(data_train)))
                # print("MC test size: {0}, Data test size: {1}\n".format(len(mc_test),
                # len(data_test)))

                reweighter_base = reweight.GBReweighter(
                    n_estimators=50,
                    learning_rate=0.1,
                    max_depth=3,
                    min_samples_leaf=1000,
                    gb_args={"subsample": 0.4},
                )

                reweighter = reweight.FoldingReweighter(reweighter_base, n_folds=2)

                reweighter.fit(
                    mc_temp,
                    data_temp,
                    original_weight=mc_weights_temp,
                    target_weight=data_weights_temp,
                )

                gbr_weights = reweighter.predict_weights(mc_temp)
                print("Length of gbr_weights: {}".format(len(gbr_weights)))

                print("Unweighted MC:\n")
                check_ks_of_expression(
                    "B0_PT", mc_temp, data_temp, mc_weights_temp, data_weights_temp
                )
                check_ks_of_expression(
                    "B0_ETA", mc_temp, data_temp, mc_weights_temp, data_weights_temp
                )

                print("GBR Weighted MC:\n")
                check_ks_of_expression(
                    "B0_PT", mc_temp, data_temp, gbr_weights, data_weights_temp
                )
                check_ks_of_expression(
                    "B0_ETA", mc_temp, data_temp, gbr_weights, data_weights_temp
                )

                print(
                    "\nAdding branch {} to file {}\n".format(
                        gbr_string, reweighted_path
                    )
                )

                full_mc[gbr_string] = gbr_weights

            branches = {
                column: numpy.dtype(full_mc[column]) for column in full_mc.columns
            }

            # print("All branches for {i}th file: ", branches)

            output = uproot.recreate(reweighted_path)
            output.mktree(tree, branches)
            output[tree].extend({branch: full_mc[branch] for branch in branches.keys()})
    # validate reweighting rule on the test part comparing 1d projections
