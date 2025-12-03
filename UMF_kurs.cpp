#include <cstdio>
#include <cmath>
#include <iostream>
#include <iomanip>
#include "vector"
#include "FEM.h"

int main()
{
   FEM fem, fem2;
   vector<double> u0, u1;
   fem.Input();
   fem.Solve();


   // На сетке 2N
  /* GenerateGrid(factor + 1);
   fem2.Input();
   fem2.Solve();
   u1 = fem2.errVec;
   double sum2 = 0;*/
   /*for (int i = 0; i < u1.size(); i++)
       sum2 += u1[i];*/
       /*for (int p = 0; p < fem2.vertices.size(); p++)
       {
           sum2 += fem2.CalculateError(p);
       }
       printf_s("2N: %.15e\n", sum2 / fem2.timeStamps.size());
       printf_s("Log2: %lf", log2((sum1 / fem.timeStamps.size()) / (sum2 / fem2.timeStamps.size())));*/
}