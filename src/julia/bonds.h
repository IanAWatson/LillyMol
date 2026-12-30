#ifndef LILLYMOL_JULIA_BONDS_H_
#define LILLYMOL_JULIA_BONDS_H_
#include "jlcxx/module.hpp"
class Bond;
int JuliaBondType(const Bond& bond);
void BindJuliaBonds(jlcxx::Module& mod);
#endif  // LILLYMOL_JULIA_BONDS_H_
