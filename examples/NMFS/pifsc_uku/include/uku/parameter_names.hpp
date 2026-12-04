#pragma once
#include <string>
#include <vector>
namespace uku {
// Model-schema labels in SS3 order; no fitted values or report metadata.
inline const std::vector<std::string> mg_names = {
    "NatM_uniform_Fem_GP_1",  "L_at_Amin_Fem_GP_1",
    "L_at_Amax_Fem_GP_1",     "VonBert_K_Fem_GP_1",
    "CV_young_Fem_GP_1",      "CV_old_Fem_GP_1",
    "Wtlen_1_Fem_GP_1",       "Wtlen_2_Fem_GP_1",
    "Mat50%_Fem_GP_1",        "Mat_slope_Fem_GP_1",
    "Eggs/kg_inter_Fem_GP_1", "Eggs/kg_slope_wt_Fem_GP_1",
    "CohortGrowDev",          "FracFemale_GP_1",
};
inline const std::vector<std::string> sr_names = {
    "SR_LN(R0)", "SR_BH_steep", "SR_sigmaR", "SR_regime", "SR_autocorr",
};
inline const std::vector<std::string> q_names = {
    "LnQ_base_Com_DSH_Old(1)", "LnQ_base_Com_DSH_Recent(2)",
    "LnQ_base_Com_ISH(3)",     "LnQ_base_Com_Trol(4)",
    "LnQ_base_Divers(7)",
};
inline const std::vector<std::string> selection_names = {
    "Size_inflection_Com_DSH_Old(1)", "Size_95%width_Com_DSH_Old(1)",
    "SizeSel_P1_Com_DSH_Recent(2)",   "SizeSel_P2_Com_DSH_Recent(2)",
    "Size_inflection_Com_ISH(3)",     "Size_95%width_Com_ISH(3)",
    "Size_inflection_Com_Trol(4)",    "Size_95%width_Com_Trol(4)",
    "Size_inflection_Com_Other(5)",   "Size_95%width_Com_Other(5)",
    "Size_inflection_Rec(6)",         "Size_95%width_Rec(6)",
    "SizeSel_P1_Divers(7)",           "SizeSel_P2_Divers(7)",
};
} // namespace uku
