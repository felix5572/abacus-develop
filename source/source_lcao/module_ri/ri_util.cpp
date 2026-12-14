//=======================
// AUTHOR : Peize Lin
// DATE :   2022-08-17
//=======================

#include "ri_util.h"

#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_cell/unitcell.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace RI_Util
{
    std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>>
    update_coulomb_param(
        const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> &coulomb_param,
        const UnitCell &ucell,
        const K_Vectors *p_kv)
    {
        std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> coulomb_param_updated = coulomb_param;
        for(std::pair<const Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>& param_list : coulomb_param_updated)
        {
            for(std::map<std::string, std::string>& param : param_list.second)
            {
                if(param.at("singularity_correction") == "spencer")
                {
                    // 4/3 * pi * Rcut^3 = V_{supercell} = V_{unitcell} * Nk
                    const double Rcut = std::pow(0.75 * p_kv->get_nkstot_nospin() * ucell.omega / (ModuleBase::PI), 1.0/3.0);
                    param["Rcut"] = ModuleBase::GlobalFunc::TO_STRING(Rcut);
                }
                else if(param.at("singularity_correction") == "revised_spencer")
                {
                    // Rcut (Bohr) is the radius of the largest sphere inside the BvK supercell: half its smallest
                    // interplanar spacing. The spacing between the planes spanned by A_j, A_k (A_i = nmp[i] * a_i * lat0)
                    // is V_supercell / |A_j x A_k| = omega * nmp[i] / (lat0^2 * |a_j x a_k|).
                    const double lat0_squared = ucell.lat0 * ucell.lat0;
                    const double spacing1 = ucell.omega * p_kv->nmp[0] / (lat0_squared * (ucell.a2 ^ ucell.a3).norm());
                    const double spacing2 = ucell.omega * p_kv->nmp[1] / (lat0_squared * (ucell.a3 ^ ucell.a1).norm());
                    const double spacing3 = ucell.omega * p_kv->nmp[2] / (lat0_squared * (ucell.a1 ^ ucell.a2).norm());
                    const double Rcut = 0.5 * std::min({spacing1, spacing2, spacing3});
                    param["Rcut"] = ModuleBase::GlobalFunc::TO_STRING(Rcut);
                }
            }
        }
        return coulomb_param_updated;
    }

    std::map<Conv_Coulomb_Pot_K::Coulomb_Method,
            std::pair<bool,
                std::map<Conv_Coulomb_Pot_K::Coulomb_Type,
                    std::vector<std::map<std::string,std::string>>>>>
    update_coulomb_settings(
        const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> &coulomb_param,
        const UnitCell &ucell,
        const K_Vectors *p_kv)
    {
        const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>>
            coulomb_param_updated = update_coulomb_param(coulomb_param, ucell, p_kv);

        // Separate the parameters into Center2 and Ewald methods
        std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> coulomb_param_center2;
        std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> coulomb_param_ewald;
        for(const std::pair<const Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>& param_list : coulomb_param_updated)
        {
            switch(param_list.first)
            {
                case Conv_Coulomb_Pot_K::Coulomb_Type::Fock:
                {
                    for(const std::map<std::string, std::string>& param : param_list.second)
                    {
                        if(param.at("singularity_correction") == "spencer" || param.at("singularity_correction") == "limits"
                            || param.at("singularity_correction") == "revised_spencer")
                        {
                            coulomb_param_center2[param_list.first].push_back(param);
                        }
                        else if (param.at("singularity_correction") == "massidda" || param.at("singularity_correction") == "carrier" )
                        {
                            coulomb_param_ewald[param_list.first].push_back(param);
                        }
                    }
                    break;
                }
                case Conv_Coulomb_Pot_K::Coulomb_Type::Erfc:
                {
                    coulomb_param_center2[param_list.first] = param_list.second; // Erfc is always calculated with Center2 method.
                    break;
                }
                default:
                {
                    throw std::invalid_argument( std::string(__FILE__) + " line " + std::to_string(__LINE__) );
                }
            }
        }

        std::map<Conv_Coulomb_Pot_K::Coulomb_Method,
            std::pair<bool,
                std::map<Conv_Coulomb_Pot_K::Coulomb_Type,
                    std::vector<std::map<std::string,std::string>>>>> coulomb_settings;

        const bool cal_center = !coulomb_param_center2.empty();
        const bool cal_ewald = !coulomb_param_ewald.empty();
        if(cal_center)
        {
            coulomb_settings[Conv_Coulomb_Pot_K::Coulomb_Method::Center2] = std::make_pair(cal_center, coulomb_param_center2);
        }
        if(cal_ewald)
        {
            coulomb_settings[Conv_Coulomb_Pot_K::Coulomb_Method::Ewald] = std::make_pair(cal_ewald, coulomb_param_ewald);
        }
        if(cal_center && cal_ewald)
        {
            coulomb_settings[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].first = false; // If both methods are available, only HF for C is needed.
        }

        return coulomb_settings;
    }
}
