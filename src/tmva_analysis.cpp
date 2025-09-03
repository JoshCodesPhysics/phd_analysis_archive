// The purpose of this script is to apply the TMVA example methods to the
// Ds_M observable data from Run I and Run II in a modular format. See the
// final function, tmva_analysis, for all variable inputs. See the functions
// read_methods and read_variables for descriptions of the method and variable
// input files. Also see josh_scripts/TMVA/input_files/read_methods.txt and
// {same_path}/read_variables.txt on the jhorswil_scripts branch of the gitlab
// for examples of the required formatting for the method and variable input
// files.
//
// In summary, the requirements are to run this script is:
// 1) A properly formatted method input file
// 2) A properly formatted variable input file
// 3) All the variables outlined in tmva_analysis(...) and required by
// train_methods(...).
// 4) Root environment sourced.

#include "tmva_operations.h"

typedef std::map<std::string, std::tuple<std::string, TMVA::Types::EMVA, int>> map_method;
typedef std::map<std::string, std::tuple<std::string, std::string, int, int, int>> map_variables;

void read_methods(map_method& use_method, std::string method_file)
{
    // This function reads the method map from the input text file.
    // The variables being read are in the following format:
    //
    // method_string option_string type_string activation_value
    //
    // Where method string is the key of the map container and also the general
    // name of the method, option_string is the required customisation string
    // for the factory object booking, type_string is a
    // string containing the TMVA::Types datatype (e.g. kBDT) and activation
    // value decides whether (1) or not (0) the method will be booked (trained).

    // Type map definition for conversion
    std::map<std::string, TMVA::Types::EMVA> type_map;

    type_map["kCuts"] = TMVA::Types::kCuts;
    type_map["kLikelihood"] = TMVA::Types::kLikelihood;
    type_map["kPDERS"] = TMVA::Types::kPDERS;
    type_map["kPDEFoam"] = TMVA::Types::kPDEFoam;
    type_map["kKNN"] = TMVA::Types::kKNN;
    type_map["kLD"] = TMVA::Types::kLD;
    type_map["kFisher"] = TMVA::Types::kFisher;
    type_map["kFDA"] = TMVA::Types::kFDA;
    type_map["kMLP"] = TMVA::Types::kMLP;
    type_map["kCFMlpANN"] = TMVA::Types::kCFMlpANN;
    type_map["kTMlpANN"] = TMVA::Types::kTMlpANN;
    type_map["kDL"] = TMVA::Types::kDL;
    type_map["kSVM"] = TMVA::Types::kSVM;
    type_map["kBDT"] = TMVA::Types::kBDT;
    type_map["kRuleFit"] = TMVA::Types::kRuleFit;

    // Defining variables to be read into from the input file
    std::string method_string, option_string, type_string;
    int activation_value;
    TMVA::Types::EMVA type_object;

    std::ifstream tmva_map;
    tmva_map.open(method_file);

    // Looping through all lines in the input file and adding the variables
    // to the use_method map
    while (tmva_map >> method_string >> option_string >> type_string >> activation_value)
    {
        type_object = type_map[type_string];
        use_method[method_string] = std::make_tuple(option_string, type_object, activation_value);
    }

    tmva_map.close();
}

void book_methods(TMVA::Factory*& factory, TMVA::DataLoader* dataloader, map_method use_method)
{
    // This function takes a TMVA factory object, a TMVA dataloader object
    // and a C++ map and books all TMVA methods to be used in the analysis.
    //
    // The C++ map is explained in the description of read_methods (above), and
    // indicates which methods are to be booked and trained. These methods are]
    // outlined in method_key_legend.txt

    // Looping through all map objects
    for (map_method::const_iterator it = use_method.begin(); it != use_method.end(); ++it)
    {
        // If binary activation value is true, book the method.
        if (std::get<2>(it->second))
        {
            TString method_tstring(it->first.c_str());
            TString option_tstring(std::get<0>(it->second).c_str());
            TMVA::Types::EMVA tmva_type = std::get<1>(it->second);
            // Booking method to factory object which is passed by ref.
            factory->BookMethod(dataloader, tmva_type, method_tstring, option_tstring);
        }
    }
}

void read_variables(map_variables& variable_map, std::string variable_file, int& number_of_lines)
{
    // This function reads variable data into a map to be processed by
    // add_variables so that they can effectively be added to the dataloader
    // object.
    //
    // The input file format is as follows:
    //
    // general_variable cut_variable expression degrees_of_freedom num_variables
    // activation_value
    //
    // - general_variable is a string containing the general name of the
    // variable branch being activated and added to the dataloader (e.g, PT or
    // ipchi2).
    // - cut_variable is a string containing the generic name of the variable
    // being cut on, with a numeric formatter $. For example: p$_PT, or another
    // example: p$_PIDK. This will be replaced by the numbers in the range
    // [1, degrees_of_freedom]
    // - expression is a string that can be the same as cut_variable, or contain
    // it in a mathematical expression such as
    // log(p$_ipchi2):=log(p$_IPCHI2_OWNPV) in order to improve the training or
    // output graphs of said variable.
    // - degrees_of_freedom dictates how many numerical variations of the same
    // variable are activated and added to the dataloader. For example, if
    // degrees_of_freedom = 3, and we are adding p$_PT, then p1_PT, p2_PT and
    // p3_PT will all be activated and added.
    // - num_variables dictates how many variables need to be activated for the
    // expression to work e.g, for the expression Ds_TAU/Ds_TAUERR, both
    // Ds_TAU and Ds_TAUERR must have their branches activated in the TTrees.
    // Therefore num_variables = 2, and the format of cut_variable is written
    // with a comma delimiter: Ds_TAU,Ds_TAUERR. This leads to the activation
    // of both, and the expression is only added to the dataloader once.
    // - activation_value dictates whether the variables will have their
    // branches activated and be added to the dataloader (1) or not (0).

    // Read variables in order:
    std::string general_variable, cut_variable, expression;
    int degrees_of_freedom, num_variables, activation_value;

    number_of_lines = 0;

    std::ifstream read_variables_file;
    read_variables_file.open(variable_file);

    // Looping through input file and storing the data in a map
    while (read_variables_file >> general_variable >> cut_variable >> expression >> degrees_of_freedom
           >> num_variables >> activation_value)
    {
        variable_map[general_variable] = std::make_tuple(
            cut_variable,
            expression,
            degrees_of_freedom,
            num_variables,
            activation_value
        );
        number_of_lines++;
    }

    read_variables_file.close();
}

void add_variables(
    TMVA::DataLoader*& dataloader,
    std::string variable_file,
    TString observable,
    bool activate_observable,
    TTree*& signal_tree,
    TTree*& background_tree
)
{
    // This function reads a map input from a text file containing string
    // keys and boolean values that indicate which branches of the TTree
    // will be activated and which
    // variables will be cut and trained on by the MVA methods chosen.
    // It processes this map and ensures that the above occurs. It takes
    // arguments for the dataloader object being modified, the variable input
    // file being read and processed, the observable being analysed (e.g, Ds_M),
    // a boolean indicating whether or not the observable branch should be
    // activated in the TTree, and the signal and background ttrees to be
    // modified.

    // ------------------ Reading phase ----------------------

    // Map to contain data from input text file
    std::map<std::string, std::tuple<std::string, std::string, int, int, int>> variable_map;

    int number_of_lines;

    // Read input text file into map
    read_variables(variable_map, variable_file, number_of_lines);

    // Activating observable branch if required
    if (activate_observable)
    {
        signal_tree->SetBranchStatus(observable, 1);
        background_tree->SetBranchStatus(observable, 1);
    }

    // --------------- Map processing phase ------------------

    // Placeholder variables to contain map data
    std::string general_variable, cut_variable, expression;
    int degrees_of_freedom, num_variables, activation_value;

    // Generating vectors for the cut variables and expressions to avoid
    // overwriting/duplication in the dataloader.
    std::vector<std::string> variable_vec, expression_vec;

    // For multiple variable branch activations (e.g lifetime)
    std::string delimiter = ",";
    bool mult_variables, mult_dof;
    std::string string_token, variable_copy, expression_copy;
    size_t string_position;

    // Replacement character to put in input file:
    std::string replace_char = "$";

    std::cout << "\n----- Variable map objects read from the input file"
              << " will now be printed -----\n";

    // Reading map
    for (map_variables::const_iterator it = variable_map.begin(); it != variable_map.end(); ++it)
    {
        // Generating readable objects from the tuple stored in
        // variable_map
        cut_variable = std::get<0>(it->second);
        expression = std::get<1>(it->second);
        degrees_of_freedom = std::get<2>(it->second);
        num_variables = std::get<3>(it->second);
        activation_value = std::get<4>(it->second);

        // Sanity check print
        std::cout << "\nMap objects: " << it->first << " " << cut_variable << " " << expression << " "
                  << degrees_of_freedom << " " << num_variables << " " << activation_value << "\n";

        // Checking for multiple variables and/or degrees of freedom
        mult_variables = num_variables > 1;
        mult_dof = degrees_of_freedom > 1;

        // Push back multiple variables to a vector string using a comma
        // delimiter if required (e.g, for Ds_TAU,Ds_TAUERR)
        if (mult_variables)
        {
            while ((string_position = cut_variable.find(delimiter)) != std::string::npos)
            {
                // Split the leftmost variable from the input string
                string_token = cut_variable.substr(0, string_position);
                // Convert to TString and append to variable vector
                variable_vec.push_back(string_token);
                // Remove this variable from the temp string
                cut_variable.erase(0, string_position + delimiter.length());
            }
        }

        // This line, in the case of mult_variables == true,
        // pushes back the variable after the last delimiter in the
        // cut_variable_temp string to the variable vector.
        //
        // In the case of mult_variables == false, this just pushes
        // back the singular variable being cut on as the
        // sole member of variable_vec. Dual purpose line I guess.
        variable_vec.push_back(cut_variable);

        // ----------------- Activation and dataloader phase ---------------

        // If we want the variable to be activated and trained, run this code
        if (activation_value)
        {
            // Looping through degrees of freedom
            for (int i = 0; i < degrees_of_freedom; i++)
            {
                // Looping through variable_vec
                for (int j = 0; j < num_variables; j++)
                {
                    // If there are multiple degrees of freedom
                    // (e.g, p1_PT, p2_PT e.t.c) then replace the
                    // $ sign in the input string with the ith + 1
                    // degree of freedom.

                    // Copy variables to avoid overwriting the
                    // originals
                    variable_copy = variable_vec[j];
                    expression_copy = expression;

                    // Replacing placeholder character $ with
                    // degree of freedom iterator i.
                    if (mult_dof)
                    {
                        boost::replace_all(variable_copy, replace_char, std::to_string(i + 1));
                        boost::replace_all(expression_copy, replace_char, std::to_string(i + 1));
                    }

                    std::cout << "Variable and expression lines: " << variable_copy << " " << expression_copy
                              << "\n";

                    // Generate an associated TString
                    // for input into the branch
                    // activation function
                    TString variable_tstring(variable_copy);
                    TString expression_tstring(expression_copy);

                    signal_tree->SetBranchStatus(variable_tstring, 1);

                    background_tree->SetBranchStatus(variable_tstring, 1);

                    // If the expression hasn't already been added
                    // then add it to the dataloader
                    if (std::find(expression_vec.begin(), expression_vec.end(), expression_copy)
                        == expression_vec.end())
                    {
                        dataloader->AddVariable(expression_tstring);
                    }

                    // Making sure this expression isn't added
                    // multiple times
                    expression_vec.push_back(expression);
                }
            }
        }
        // Clear variable vec for next map object to be processed.
        variable_vec.clear();
    }

    signal_tree->SetBranchStatus("gbr_weight", 1);
    // Finished processing map and modifying the dataloader and TTrees.
}

void train_methods(
    std::string method_input_file,
    std::string variable_input_file,
    std::vector<TString> io_tstrings,
    double signal_weight,
    double background_weight,
    TCut signal_cut,
    TCut background_cut,
    const char* extra_mc_cut
)
{
    // Train methods is a general purpose function used to call all of the
    // functions defined above (reading and booking methods, reading and
    // activating/adding variables to be trained on) but also runs the
    // miscellaneous TMVA dataloader and factory commands to prepare everything
    // for training, testing and evaluation. Once these have run, an output
    // root file is generated and the TMVA GUI automatically opens it.
    //
    // This function takes as input (in order):
    //
    // - A map containing all of the TMVA::Types required to read
    // the input methods file
    // - The method and variable input file paths
    // - The input root files for the signal and background TTrees
    // to be sourced from
    // - The path of the decay tree within these root files
    // - The name of the output file and factory object
    // - The options string for the factory object generation
    // - The observable being analysed (e.g, Ds_M)
    // - A boolean to indicate if this observable should be activated
    // and added to the dataloader
    // - The signal and background weights
    // - Strings containing the signal and background cut ranges for
    // the root files being processed (e.g, "1945 < Ds_M < 1995")
    // - A dataloader options string for when the training and test
    // trees are being prepared

    // Generate method map to be read in to
    map_method use_method;

    std::cout << std::endl;
    std::cout << "==> Start TMVAClassification" << std::endl;

    TString signal_input_file = io_tstrings[0];
    TString background_input_file = io_tstrings[1];
    TString decay_tree_path = io_tstrings[2];
    TString output_root_dir = io_tstrings[3];
    TString outfile_name = io_tstrings[4];
    TString factory_options = io_tstrings[5];
    TString dataloader_options = io_tstrings[6];
    TString observable = io_tstrings[7];

    // ------------------- Preparation phase --------------------

    // Generating signal and background TTrees from the input file strings
    // and decay tree path
    std::cout << "Input signal file: " << signal_input_file << "\n";
    std::cout << "Input background file: " << background_input_file << "\n";
    TFile* input_signal = new TFile(signal_input_file);
    TTree* signal_tree = (TTree*) input_signal->Get(decay_tree_path);
    TFile* input_background = new TFile(background_input_file);
    TTree* background_tree = (TTree*) input_background->Get(decay_tree_path);

    // if (strcmp(extra_mc_cut, "true")) {
    // std::cout << "Applying extra cut on MC: " << extra_mc_cut << "\n";
    // }

    TString filtered_signal_path = output_root_dir + "filtered_signal_tree.root";

    // Placeholder TFile for new filtered TTree.
    TFile* filtered_signal = new TFile(filtered_signal_path, "recreate");
    // Filtered signal ttree
    // TTree* signal_tree = signal_tree_unfiltered->CopyTree(extra_mc_cut);

    // Deactivating all branches so that the useful ones can be reactivated
    // later (if you don't do this then the branch read is excessively slow)
    signal_tree->SetBranchStatus("*", 0);
    background_tree->SetBranchStatus("*", 0);

    TString output_root_file = output_root_dir + outfile_name;
    TFile* output_file = TFile::Open(output_root_file, "RECREATE");
    std::cout << "Output root file: " << output_root_file << "\n";

    // ---------- Generating TMVA factory and dataloader objects ----------

    std::cout << "Generating TMVA factory and dataloader...\n";
    TMVA::Factory* factory = new TMVA::Factory("tmva_factory", output_file, factory_options);

    TMVA::DataLoader* dataloader = new TMVA::DataLoader("dataset");

    // Activate and add variables from the variable input file
    add_variables(
        dataloader,
        variable_input_file,
        observable,
        true,  // activate_observable
        signal_tree,
        background_tree
    );

    // background_weight = (signal_tree->GetEntries() * 1.0)
    // / (background_tree->GetEntries());
    // Dealing with weights
    dataloader->AddSignalTree(signal_tree, signal_weight);
    dataloader->SetSignalWeightExpression("gbr_weight");
    dataloader->AddBackgroundTree(background_tree, background_weight);


    std::cout << "Preparing training and test tree...\n";
    dataloader->PrepareTrainingAndTestTree(signal_cut, background_cut, dataloader_options);

    // Read methods from the method input file into the use_method map
    read_methods(use_method, method_input_file);

    // Printing methods map to ensure reading took place correctly
    std::cout << "\nPrinting methods map: \n";

    for (map_method::const_iterator it = use_method.begin(); it != use_method.end(); ++it)
    {
        std::cout << it->first << ": " << std::get<1>(it->second) << " , " << std::get<2>(it->second) << "\n";
    }

    std::cout << std::endl;

    TStopwatch time_to_book;
    std::cout << "Beginning booking procedure\n";
    time_to_book.Start();

    // Booking the methods stored in use_method
    book_methods(factory, dataloader, use_method);

    time_to_book.Stop();
    std::cout << "Time taken for booking: ";
    time_to_book.Print();
    std::cout << std::endl;

    // Train MVAs using the set of training events
    factory->TrainAllMethods();

    // Evaluate all MVAs using the set of test events
    factory->TestAllMethods();

    // Evaluate and compare performance of all configured MVAs
    factory->EvaluateAllMethods();

    // Save the output
    output_file->Close();

    std::cout << "==> Wrote root file: " << output_file->GetName() << std::endl;
    std::cout << "==> TMVAClassification is done!" << std::endl;

    delete factory;
    delete dataloader;
    // Launch the GUI for the root macros
    if (!gROOT->IsBatch())
    {
        // Commented because cmake is being difficult
        // TMVA::TMVAGui(output_root_file);
    }
}

/*
int main(int argc, ) {
  // This is the macro function to be called by root. Enter all inputs
  // here and call train_methods(...) to generate TMVA root output file
  // and run the GUI.

  std::cout << "Sourcing functions from tmva_analysis.cpp...\n";
}
*/
