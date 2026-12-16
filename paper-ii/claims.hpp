// Shared outward enclosures. phase.cpp proves qCap() and rootTime().
// bends.cpp proves curvatureCap(). Edges and quiet import the indicated bounds.
#pragma once
#include "phase.hpp"
namespace phase {
I rootTime(int k){
    check(k==1||k==2,"root index");
    I a=dec(k==1?"652.443882460501761224145961505324599":"1488.199725798106848371979136901563065");
    return a+I(0,tiny(33).u);
}
I qCap(){return {dec(".998990876204673623").l,dec(".998990876204673624").u};}
I curvatureCap(){return {dec(".416079139143").l,dec(".416504489058").u};}
void subset(const I&x,const I&outer,const string&s){
    check(outer.l<=x.l&&x.u<=outer.u,s+" "+fmt(x,36));
}
}
