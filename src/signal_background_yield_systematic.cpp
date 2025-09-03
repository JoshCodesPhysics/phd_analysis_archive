#include "signal_background_yield_systematic.h"

#include "araw_seed_study.h"
#include "generate_rooplot.h"
#include "prs_accessories.h"
#include "signal_plot_toolkit.h"
#include "simultaneous_objects.h"
#include "split_by_year_and_polarity.h"

/**
 Generate P(x) = exp(-(1/2) * (x-m)^T C^-1 (x-m))
where x is the variable being 'drawn' from a fit parameter,
m is the mean (\mu), C is the covariance matrix of the fit parameters and
T denotes the transpose of a vector/matrix

The approach:
- Let u = x - m; P(u) = exp(-(1/2) * u^T C^-1 u)
- Define Lv = u so that C = LL^T = L^T L
- Then u^T C^-1 u -> v^T L^T C^-1 L v
- Since L^T = L^-1 C, the above line becomes
v^T L^-1 C C^-1 L v = v^T v
- Therefore P(v) = exp(-(1/2) v^T v) = \prod_i(exp((-1/2) * v_i^2))
- This is expressed in the for loop below, where _triangular_matrix is
L, drawn_variable is x, mu is _mean and random_unit_vector is v ->
x = Lv + mu
*/

gaussian_multi_dim::gaussian_multi_dim(const TMatrixD& covariance_matrix, const std::vector<double>& mean)
{
    _mean = mean;
    TMatrixD covar_copy = covariance_matrix;
    std::cout << "\nCovariance matrix: \n";
    covariance_matrix.Print();
    TDecompChol decomposed_matrix(covar_copy);
    decomposed_matrix.Decompose();
    std::cout << "\nDecomposed matrix: \n";
    decomposed_matrix.Print();
    std::cout << "\nU matrix: \n";
    decomposed_matrix.GetU().Print();
    _triangular_matrix = new TMatrixD(decomposed_matrix.GetU());
    std::cout << "\nTriangular matrix: \n";
    _triangular_matrix->Print();
}

std::vector<double> gaussian_multi_dim::draw_variables() const
{
    int dimension = (int) _mean.size();
    std::vector<double> drawn_variable(_mean.size(), 0);
    std::vector<double> random_unit_vector(_mean.size(), 0);

    // std::cout << "\n ---- Drawing variables ------ \n\n";
    for (int i{0}; i != dimension * dimension; ++i)
    {
        int modulo{i % dimension};
        int index{i / dimension};

        if (modulo == 0)
        {
            random_unit_vector[index] = gRandom->Gaus();

            // std::cout << "Assigning unit vector at index " << index << " to "
            // << random_unit_vector[index] << "\n";

            drawn_variable[index] += _mean[index];

            // std::cout << "Adding mean = " << _mean[index]
            // << " to draw vector at index " << index << "\n";
        }


        if (_triangular_matrix->operator()(modulo, index) != 0.0)
        {
            drawn_variable[modulo] += _triangular_matrix->operator()(modulo, index) * random_unit_vector[index];

            // std::cout << "Adding "
            // << _triangular_matrix->operator()(modulo, index)
            // << " * " << random_unit_vector[index] << " = "
            // << _triangular_matrix->operator()(modulo, index)
            // * random_unit_vector[index] <<  " to draw vector at index "
            // << modulo << " with new sum " << drawn_variable[modulo]
            // << "\n";
        }
    }
    // std::cout << "\n\n";

    return drawn_variable;
}

void fit_mc_obtain_mean_and_covariance_matrix(input_data generic_inputs, tmva_objects tmva_info)
{
    // Fit MC and retrieve mean and covariance matrix
    generic_inputs._mc_or_rd = true;
    generic_inputs._blinded_acp_study = true;
    tmva_info._new_cb_branches = 1;
    generic_inputs._data_collection_option = 2;

    std::vector<std::vector<std::string>> data_properties;
    std::vector<std::vector<std::string>> data_combined_properties;
    std::vector<std::vector<std::string>> mc_properties;
    std::vector<std::vector<std::string>> mc_combined_properties;

    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        mc_combined_properties
    );

    fit_objects fitobjs = generate_and_fit_model(generic_inputs, tmva_info);

    RooFitResult* fit_result = fitobjs._fit_result;
    std::cout << "Chi2: " << fitobjs._chi_squared << "\n";

    // std::vector<std::string> observable_strings =
    // generic_inputs.get_observable_strings();

    // RooRealVar* observable = (fitobjs._observable_and_yields)[0];

    // Without this line the plot just doesn't work
    // observable->setBins(std::stoi(observable_strings[4]));
    // int ymax = std::stoi(observable_strings[7]);

    // std::string plot_full_path =
    // generate_plot_filename(generic_inputs);

    // TCanvas* canvas = new TCanvas("canvas", "canvas", 2560, 1440);
    // plot_on_canvas(fitobjs, ymax, generic_inputs, canvas);
    // // canvas->Update();
    // canvas->SaveAs((plot_full_path + ".tex").c_str());

    TMatrixD covariance_matrix = TMatrixD(fit_result->covarianceMatrix());

    std::cout << "\nCovariance matrix with redundant row:\n";
    covariance_matrix.Print();

    int num_fixed_parameters{2};

    TMatrixD new_covariance_matrix(
        covariance_matrix.GetNrows() - num_fixed_parameters,
        covariance_matrix.GetNrows() - num_fixed_parameters
    );

    const RooArgList& mean_args = fit_result->floatParsFinal();
    std::vector<double> mean(mean_args.size());
    std::vector<double> new_mean(mean_args.size() - num_fixed_parameters);

    int matrix_row_counter{0};
    int matrix_column_counter{0};
    std::vector<std::string> b0_mc_parameters;
    std::vector<std::string> bs_mc_parameters;

    for (unsigned i{0}; i < mean.size(); i++)
    {
        std::string row_parameter{std::string(mean_args[i].GetName())};

        mean[i] = dynamic_cast<RooRealVar*>(mean_args.at(i))->getValV();
        // std::cout << "Iterating row " << row_parameter << "\n";
        if (!(row_parameter.compare("b0_sigmaLR") == 0) && !(row_parameter.compare("b0_beta") == 0))
        {
            b0_mc_parameters.push_back(row_parameter);
            std::string bs_parameter = row_parameter;
            boost::replace_all(bs_parameter, "b0", "bs");
            bs_mc_parameters.push_back(bs_parameter);

            for (unsigned j{0}; j < mean.size(); j++)
            {
                std::string column_parameter{std::string(mean_args[j].GetName())};

                if (!(column_parameter.compare("b0_sigmaLR") == 0)
                    && !(column_parameter.compare("b0_beta") == 0))
                {
                    new_covariance_matrix(matrix_row_counter, matrix_column_counter) = covariance_matrix(i, j);

                    std::cout << "Adding matrix element " << covariance_matrix(i, j) << " for parameters "
                              << row_parameter << ", " << column_parameter << "\n";

                    // std::cout << "New row, column: "
                    // << matrix_row_counter << ", "
                    // << matrix_column_counter << "\n";

                    matrix_column_counter++;
                }
                else
                {
                    // std::cout << "Skipping " << i << ", " << j
                    // << " matrix element\n";
                }
            }
            matrix_column_counter = 0;

            new_mean[matrix_row_counter] = mean[i];
            matrix_row_counter++;
        }
    }

    std::cout << "Mean vector: \n";
    for (unsigned i{0}; i < new_mean.size(); i++)
    {
        std::cout << b0_mc_parameters[i] << ": " << new_mean[i] << "\n";
    }

    gaussian_multi_dim gmd(new_covariance_matrix, new_mean);

    generic_inputs._mc_or_rd = false;

    simultaneous_objects* simult_objects = new simultaneous_objects(generic_inputs, tmva_info);

    std::vector<std::string> data_parameters;
    std::vector<RooRealVar*> data_variables = get_pdf_variables(simult_objects->_positive_p3_model->_total_model
    );
    int b0_araw_index{0};
    int bs_araw_index{0};
    int counter{0};

    for (RooRealVar* data_variable : data_variables)
    {
        data_parameters.push_back(std::string(data_variable->GetName()));
        if (data_parameters.back().compare("_acp_b0") == 0)
        {
            b0_araw_index = counter;
        }
        else if (data_parameters.back().compare("_acp_bs") == 0)
        {
            bs_araw_index = counter;
        }
        counter++;
    }

    delete simult_objects;

    int num_fits{1000};
    std::vector<double> b0_araws;
    std::vector<double> bs_araws;
    std::vector<double> b0_araw_errs;
    std::vector<double> bs_araw_errs;
    std::vector<double> chi2s;
    std::vector<int> convergence_status;

    int reasonable_counter{0};
    while (reasonable_counter < num_fits)
    {
        std::vector<double> draw_vector = gmd.draw_variables();

        // RooFitResult* drawn_fit_result =
        // new RooFitResult(*fitobjs._fit_result);
        simultaneous_objects* sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        // Assign drawn parameters to this fit object
        std::vector<RooRealVar*> pos_variables = get_pdf_variables(sim_objects->_positive_p3_model->_total_model
        );

        std::vector<RooRealVar*> neg_variables = get_pdf_variables(sim_objects->_negative_p3_model->_total_model
        );

        // Cruijff parameters are all the same for B0 and Bs except mean
        // Need to replace all except Bs mean

        std::cout << "\n\n";
        for (unsigned j{0}; j < data_parameters.size(); j++)
        {
            for (unsigned k{0}; k < b0_mc_parameters.size(); k++)
            {
                bool reassign = ((data_parameters[j].compare(b0_mc_parameters[k]) == 0)
                                 || (data_parameters[j].compare(bs_mc_parameters[k]) == 0))
                                && (data_parameters[j].compare("b0_mean") != 0)
                                && (data_parameters[j].compare("bs_mean") != 0)
                                && (data_parameters[j].compare("b0_sigmaR")
                                    && (data_parameters[j].compare("bs_sigmaR")));

                if (reassign)
                {
                    std::cout << "Reassigning to drawn value for " << data_parameters[j] << ": "
                              << pos_variables[j]->getVal() << " -> " << draw_vector[k] << "\n";

                    pos_variables[j]->setVal(draw_vector[k]);
                    neg_variables[j]->setVal(draw_vector[k]);
                    break;
                }
                else if (k == b0_mc_parameters.size() - 1)
                {
                    // std::cout << data_parameters[j]
                    // << " was not reassigned...\n";
                }
            }
        }
        std::cout << "\n\n";

        sim_objects->fit_pdfs(generic_inputs);
        if (reasonable_counter == num_fits - 1)
        {
            sim_objects->plot_simultaneous(generic_inputs, tmva_info);
        }

        chi2s.push_back(
            (sim_objects->_positive_p3_fit_objs._chi_squared + sim_objects->_negative_p3_fit_objs._chi_squared)
            / 2.0
        );
        convergence_status.push_back(sim_objects->_positive_p3_fit_objs._fit_result->status());

        if ((chi2s.back() < 10.0) && (convergence_status.back() == 0))
        {
            b0_araws.push_back(pos_variables[b0_araw_index]->getVal());
            bs_araws.push_back(pos_variables[bs_araw_index]->getVal());
            b0_araw_errs.push_back(pos_variables[b0_araw_index]->getError());
            bs_araw_errs.push_back(pos_variables[bs_araw_index]->getError());

            std::cout << "\nB0 and Bs araws: " << b0_araws.back() << ", " << bs_araws.back() << "\n";

            reasonable_counter++;
        }

        delete sim_objects;
    }

    std::cout << "Average chi2 values:\n";
    for (unsigned i{0}; i < chi2s.size(); i++)
    {
        if (!(chi2s[i] < 10.0) && (convergence_status[i] == 0))
        {
            if (convergence_status[i] != 0)
            {
                std::cout << "\nFit did not converge\n";
            }
            else
            {
                std::cout << "\nChi2 too high\n";
            }
        }
        std::cout << chi2s[i] << " ";
    }
    std::cout << "\n";

    std::cout << "Number of reasonable fits: " << reasonable_counter << "/" << chi2s.size() << "\n";

    double_vectors araw_distributions = {b0_araws, b0_araw_errs, bs_araws, bs_araw_errs};

    std::vector<std::string> varnames = {"B0 A_raw", "B0 A_raw error", "Bs A_raw", "Bs A_raw error"};

    std::cout << "\n";
    for (unsigned i{0}; i < araw_distributions.size(); i++)
    {
        std::tuple<double, double, double> mean_stddev_rms = mean_stddev_rms_calc(araw_distributions[i]);

        std::cout << varnames[i] << " mean: " << std::get<0>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " standard deviation: " << std::get<1>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " RMS: " << std::get<2>(mean_stddev_rms) << "\n";

        plot_acp_seed_dist(generic_inputs, araw_distributions[i], varnames[i]);
    }


    delete gmd._triangular_matrix;
}

void fit_data_obtain_hilldini_mean_covariance_matrix(input_data generic_inputs, tmva_objects tmva_info)
{
    // Obtain sigmaR uncertainty on regular fit to data, then use this and the
    // hilldini sigma_p mean to refit many times with gaussian distribution of
    // sigma_p to obtain the standard deviation of Araw

    generic_inputs._mc_or_rd = false;
    generic_inputs._blinded_acp_study = true;
    tmva_info._new_cb_branches = 1;
    generic_inputs._data_collection_option = 2;

    std::vector<std::vector<std::string>> data_properties;
    std::vector<std::vector<std::string>> data_combined_properties;
    std::vector<std::vector<std::string>> mc_properties;
    std::vector<std::vector<std::string>> mc_combined_properties;

    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        mc_combined_properties
    );

    simultaneous_objects* sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

    sim_objects->fit_pdfs(generic_inputs);

    // RooFitResult* fit_result =
    // sim_objects->_positive_p3_fit_objs._fit_result;

    std::cout << "Chi2: " << sim_objects->_positive_p3_fit_objs._chi_squared << "\n";

    // Assign drawn parameters to this fit object
    int bs_sigmar_index{0};
    int b0_araw_index{0};
    int bs_araw_index{0};
    std::vector<RooRealVar*> pos_variables = get_pdf_variables(sim_objects->_positive_p3_model->_total_model);

    for (unsigned i{0}; i < pos_variables.size(); i++)
    {
        std::string varname = pos_variables[i]->GetName();
        if (varname.compare("bs_sigmaR") == 0)
        {
            std::cout << "Bs SigmaR Index found: " << i << "\n";
            bs_sigmar_index = i;
        }
        else if (varname.compare("_acp_b0") == 0)
        {
            b0_araw_index = i;
        }
        else if (varname.compare("_acp_bs") == 0)
        {
            bs_araw_index = i;
        }
    }

    // std::vector<RooRealVar*> neg_variables =
    // get_pdf_variables(sim_objects->_negative_p3_model->_total_model);

    double sigmap_mean{8.84317};
    double sigmar_uncertainty{pos_variables[bs_sigmar_index]->getError()};

    int num_fits{1000};
    delete sim_objects;

    std::vector<double> b0_araws;
    std::vector<double> bs_araws;
    std::vector<double> b0_araw_errs;
    std::vector<double> bs_araw_errs;
    std::vector<double> chi2s;
    std::vector<int> convergence_status;

    int reasonable_counter{0};
    int counter{0};
    // std::cout << "\n ---- Drawing variables ------ \n\n";
    while ((reasonable_counter < num_fits) || (counter > (2 * num_fits)))
    {
        double random_unit = gRandom->Gaus();
        double sigmap_drawn{sigmap_mean};
        sigmap_drawn += sigmar_uncertainty * random_unit;
        std::cout << "Counter, reasonable counter, sigma_p drawn: " << counter << ", " << reasonable_counter
                  << ", " << sigmap_drawn << "\n";

        simultaneous_objects*
            simul_objects = new simultaneous_objects(generic_inputs, tmva_info, 1, "", sigmap_drawn);
        simul_objects->fit_pdfs(generic_inputs);

        pos_variables = get_pdf_variables(simul_objects->_positive_p3_model->_total_model);

        if (reasonable_counter == num_fits - 1)
        {
            simul_objects->plot_simultaneous(generic_inputs, tmva_info);
        }

        chi2s.push_back(
            (simul_objects->_positive_p3_fit_objs._chi_squared
             + simul_objects->_negative_p3_fit_objs._chi_squared)
            / 2.0
        );
        convergence_status.push_back(simul_objects->_positive_p3_fit_objs._fit_result->status());

        if ((chi2s.back() < 10.0) && (convergence_status.back() == 0))
        {
            b0_araws.push_back(pos_variables[b0_araw_index]->getVal());
            bs_araws.push_back(pos_variables[bs_araw_index]->getVal());
            b0_araw_errs.push_back(pos_variables[b0_araw_index]->getError());
            bs_araw_errs.push_back(pos_variables[bs_araw_index]->getError());

            std::cout << "\nB0 and Bs araws: " << b0_araws.back() << ", " << bs_araws.back() << "\n";

            reasonable_counter++;
        }

        delete simul_objects;
        counter++;
    }

    std::cout << "Average chi2 values:\n";
    for (unsigned i{0}; i < chi2s.size(); i++)
    {
        if (!(chi2s[i] < 10.0) && (convergence_status[i] == 0))
        {
            if (convergence_status[i] != 0)
            {
                std::cout << "\nFit did not converge\n";
            }
            else
            {
                std::cout << "\nChi2 too high\n";
            }
        }
        std::cout << chi2s[i] << " ";
    }
    std::cout << "\n";

    std::cout << "Number of reasonable fits: " << reasonable_counter << "/" << chi2s.size() << "\n";

    double_vectors araw_distributions = {b0_araws, b0_araw_errs, bs_araws, bs_araw_errs};

    std::vector<std::string> varnames = {"B0 A_raw", "B0 A_raw error", "Bs A_raw", "Bs A_raw error"};

    std::cout << "\n";
    for (unsigned i{0}; i < araw_distributions.size(); i++)
    {
        std::tuple<double, double, double> mean_stddev_rms = mean_stddev_rms_calc(araw_distributions[i]);

        std::cout << varnames[i] << " mean: " << std::get<0>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " standard deviation: " << std::get<1>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " RMS: " << std::get<2>(mean_stddev_rms) << "\n";

        plot_acp_seed_dist(generic_inputs, araw_distributions[i], varnames[i]);
    }
}