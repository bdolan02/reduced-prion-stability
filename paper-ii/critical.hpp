// Shared interfaces. Times use the original model clock. rv is a width
// in the normalized gap v=d/10^-n. All bounds use exact decimal inputs.
#pragma once
#include "phase.hpp"
#ifndef GAP_CAP
#define GAP_CAP 6
#endif
namespace first {
using namespace phase;
constexpr int decade=GAP_CAP;
static_assert(6<=decade&&decade<=9);
constexpr int polarity=decade==9?-1:1;
constexpr int lastPanel=decade==6?1863:decade==7?3463:decade==8?5072:6751;
constexpr int startGrid=decade==6?128:64;
constexpr int baseSteps=decade==9?488:96;
const I radius=dec(".32"),rv=tiny(6);
#if GAP_CAP==6
const I c=dec("236.4847370421912163"),t0=dec("7452.66788690907061313"),rt=dec(".0001");
const I left=I(3)*tiny(18),right=I(5)*tiny(18);
const char *lowText="7452.6678",*highText="7452.667887";
#else
const I rt=dec(".0006"),left=-tiny(8),right=tiny(8);
#if GAP_CAP==7
const I c=dec("219.0837787348855959"),t0=dec("13852.36991388424897434");
const char *lowText="13852.3694",*highText="13852.369914";
#elif GAP_CAP==8
const I c=dec("181.0223449443520192"),t0=dec("20288.46127732475211363");
const char *lowText="20288.4608",*highText="20288.461278";
#else
const I c=dec("1393.2785122853490264"),t0=dec("27004.56520582924148108");
const char *lowText="27004.5647",*highText="27004.565206";
#endif
#endif
const I low=dec(lowText),high=dec(highText);
void check_interface(){
    check((t0-rt).u<low.l&&(t0+rt).l>high.u,"clock overlap");
    check((t0+left).l>low.u&&(t0+right).u<high.l&&mag(left).u<=right.u&&left.u<right.l,
          "local contact inside horizon");
}
}
