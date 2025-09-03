#include "lzero_asymmetry.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

void toy_tis_asymmetry_test(input_data generic_inputs, tmva_objects tmva_info)
{
    // Toy example to convince folks that my tis efficiency/asymmetry
    // calculation is right

    // TIS &&! TOS, TOS && !TIS, TIS && TOS
    std::vector<int> categories(3, 0);

    int num_events{1000000};
    double cut_one{0.33};
    double cut_two{0.66};
    for (int i{0}; i < num_events; i++)
    {
        TRandom3 category(i);
        double random{category.Rndm()};
        // categories[floor(category.Rndm() / 0.33)]++;
        if (random <= cut_one)
        {
            categories[0]++;
        }
        else if (random > cut_one && random <= cut_two)
        {
            categories[1]++;
        }
        else
        {
            categories[2]++;
        }
    }

    std::cout << "Category counts: " << categories[0] << ", " << categories[1] << ", " << categories[2] << "\n";

    double efficiency{(1.0 * categories[2]) / (categories[1] + categories[2])};
    double ntos_err = std::sqrt(num_events * (1 - cut_one) * (1.0 - (1 - cut_one)));
    double ntis_and_tos_err = std::sqrt(num_events * (1 - cut_two) * (1.0 - (1 - cut_two)));
    double efficiency_err = efficiency
                            * std::sqrt(
                                std::pow(ntos_err / (categories[1] + categories[2]), 2)
                                + std::pow(ntis_and_tos_err / categories[2], 2)
                            );

    std::cout << "TIS efficiency: " << efficiency << " \\pm " << efficiency_err << "\n";
}