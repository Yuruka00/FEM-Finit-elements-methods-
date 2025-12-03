#include <cstdio>
#include <cmath>
#include <iostream>
#include <iomanip>
#include "vector"
#include "FEM.h"
#include "slae.h"

double FEM::f_lambda()
{
	return 1.0;
}

double FEM::f_sigma()
{
	return 1.0;
}

double FEM::f_hi()
{
	return 1.0;
}

double FEM::function(int v, int area, int tNum)
{
	double x = points[v].x;
	double y = points[v].y;
	double t = timeLine[tNum];
	double h = 1e-4;

	return -cos(t) - sin(t);

}

double FEM::f_beta(int v, int area)
{
	return NAN;
}

double FEM::u_beta(int v, int area)
{
	return NAN;
}

double FEM::theta(int v, int area)
{
	switch (area) {
	case 1:
		return -1;
	case 2:
		return 1;
	}
}
/*
double FEM::ComputeAvrLambda(Triangle tr)
{
	return (f_lambda(tr.v1, tr.area) + f_lambda(tr.v2, tr.area) + f_lambda(tr.v3, tr.area)) / 3.0;
}

double FEM::ComputeAvrSigma(Triangle tr)
{
	return (f_sigma(tr.v1, tr.area) + f_sigma(tr.v2, tr.area) + f_sigma(tr.v3, tr.area)) / 3.0;
}*/

double FEM::Ug(int v, int tInd)
{
	return Ug(points[v].x, points[v].y, timeLine[tInd]);
}

double FEM::Ug(double x, double y, double t)
{
	return cos(t);
}

void FEM::Input()
{
	FILE* file;
	if (fopen_s(&file, "points.txt", "r"))
		return;
	double tStart, tEnd, tStep;

	fscanf_s(file, "%lf %lf %lf", &tStart, &tStep, &tEnd);
	int tIntervalNum = (tEnd - tStart) / tStep;
	timeLine.reserve(tIntervalNum + 1);
	for (int i = 0; i < tIntervalNum; i++)
		timeLine.push_back(tStart + tStep * i);
	timeLine.push_back(tEnd);

	int num;
	fscanf_s(file, "%d", &num);
	Point tempVert{};

	N = num;

	for (int i = 0; i < num; i++)
	{
		fscanf_s(file, "%lf %lf", &tempVert.x, &tempVert.y);
		points.push_back(tempVert);
	}
	fclose(file);

	if (fopen_s(&file, "triangles.txt", "r"))
		return;

	fscanf_s(file, "%d", &num);
	Triangle tempTri{};

	areasNum = num;

	for (int i = 0; i < num; i++)
	{
		fscanf_s(file, "%d %d %d %d", &tempTri.v1, &tempTri.v2, &tempTri.v3, &tempTri.area);
		tempTri.v1--;
		tempTri.v2--;
		tempTri.v3--;
		triangles.push_back(tempTri);
	}
	fclose(file);

	if (fopen_s(&file, "boundConds.txt", "r"))
		return;

	fscanf_s(file, "%d", &num);
	FirstBound firstBoundT{};
	SecondBound secondBoundT{};
	ThirdBound thirdBoundT{};

	for (int i = 0; i < num; i++)
	{
		int type;
		fscanf_s(file, "%d", &type);
		switch (type)
		{
		case 1:
			fscanf_s(file, "%d %d", &firstBoundT.v, &firstBoundT.areaNum);
			firstBoundT.v--;
			firstBound.push_back(firstBoundT);
			break;
		case 2:
			fscanf_s(file, "%d %d %d", &secondBoundT.v1, &secondBoundT.v2, &secondBoundT.areaNum);
			secondBoundT.v1--;
			secondBoundT.v2--;
			secondBound.push_back(secondBoundT);
			break;
		case 3:
			fscanf_s(file, "%d %d %d %d", &thirdBoundT.v1, &thirdBoundT.v2, &thirdBoundT.betaAreaNum, &thirdBoundT.UbetaAreaNum);
			thirdBoundT.v1--;
			thirdBoundT.v2--;
			thirdBound.push_back(thirdBoundT);
			break;
		default:
			break;
		}
	}
	fclose(file);
}


void FEM::Solve()
{
	SLAE slae;
	q3.resize(N);
	q2.resize(N);
	q1.resize(N);
	for (int i = 0; i < N; i++)
		q3[i] = Ug(points[i].x, points[i].y, timeLine[0]);

	for (int i = 0; i < N; i++)
		q2[i] = Ug(points[i].x, points[i].y, timeLine[1]);

	for (int i = 0; i < N; i++)
		q1[i] = Ug(points[i].x, points[i].y, timeLine[2]);


	qarr.push_back(q3);
	qarr.push_back(q2);
	qarr.push_back(q1);



	ComputePortrait();
	AllocateMemory();


	for (int j = 3; j < timeLine.size(); j++)
	{
		double dt0, dt1, dt2, dt3, dt4, dt5;

		dt0 = timeLine[j] - timeLine[j - 1];
		dt1 = timeLine[j] - timeLine[j - 2];
		dt2 = timeLine[j] - timeLine[j - 3];
		dt3 = timeLine[j - 1] - timeLine[j - 2];
		dt4 = timeLine[j - 1] - timeLine[j - 3];
		dt5 = timeLine[j - 2] - timeLine[j - 3];

		double sigma_C0;
		sigma_C0 = (dt0 * dt1 + dt0 * dt2 + dt1 * dt2) / (dt0 * dt1 * dt2);

		double hi_C0;
		hi_C0 = 2 * (dt0 + dt1 + dt2) / (dt0 * dt1 * dt2);


		ClearMatrices();
		ComputeGlobalMs(j);


		for (int i = 0; i < ig[N]; i++) {
			gglA[i] = f_hi() * hi_C0 * gglM[i] + f_sigma() * sigma_C0 * gglM[i] + f_lambda() * gglG[i];
			gguA[i] = f_hi() * hi_C0 * gguM[i] + f_sigma() * sigma_C0 * gguM[i] + f_lambda() * gguG[i];
		}
		for (int i = 0; i < N; i++)
			diA[i] = f_hi() * hi_C0 * diM[i] + f_sigma() * sigma_C0 * diM[i] + f_lambda() * diG[i];

		ComputeGlobalB(dt0, dt1, dt2, dt3, dt4, dt5);


		ComputeBorderCond(j);
		slae.Input(N, 10000, 1e-32, ig.data(), jg.data(), gglA.data(), gguA.data(), diA.data(), b.data());
		slae.MethodOfConjugateGradientsForSymMatrix();

		q.insert(q.end(), &slae.x[0], &slae.x[slae.n]);
		qarr.push_back(q);
		cout << "t = " << timeLine[j] << " inaccuracy: " << scientific << ComputeNorm(q, j) << endl;


		for (double el : q)
			printf_s("%.14e\n", el);
		printf_s("\n");

		for (int i = 0; i < points.size(); i++)
			printf_s("%.14e\n", Ug(i, j));
		printf_s("\n\n");


		errVec.push_back(ComputeNorm(q, j));
		q3 = q2;
		q2 = q1;
		q1 = q;
		q.clear();
	}
}



double FEM::Alpha(Triangle tr, int k, int i)
{

	if (k == 1) {
		switch (i)
		{
		case 0:
			return points[tr.v2].y - points[tr.v3].y;
		case 1:
			return points[tr.v3].y - points[tr.v1].y;
		case 2:
			return points[tr.v1].y - points[tr.v2].y;
		default:
			return NAN;
		}
	}
	else if (k == 2) {
		switch (i)
		{
		case 0:
			return points[tr.v3].x - points[tr.v2].x;
		case 1:
			return points[tr.v1].x - points[tr.v3].x;
		case 2:
			return points[tr.v2].x - points[tr.v1].x;
		default:
			return NAN;
		}
	}
	else
		return NAN;
}


void FEM::ComputeLocalM(Triangle tr)
{
	std::copy(&M0[0][0], &M0[0][0] + 9, &M[0][0]);
	double koeff = fabs(ComputeDet(tr)) / 24.0;
	for (int i = 0; i < 3; i++)
	{
		for (int j = 0; j < 3; j++)
			M[i][j] *= koeff;
	}
}

void FEM::ComputeLocalG(Triangle tr)
{
	double koeff = 1.0 / (fabs(ComputeDet(tr)) * 6.0);

	for (int i = 0; i < 3; i++)
	{
		for (int j = 0; j < 3; j++) {
			G[i][j] = 0;
			int helper[3] = { tr.v1, tr.v2, tr.v3 };
			for (int k = 0; k < 3; k++)
			{
				G[i][j] += koeff * (Alpha(tr, 1, i) * Alpha(tr, 1, j) + Alpha(tr, 2, i) * Alpha(tr, 2, j));
			}
		}
	}
}

void FEM::ComputeLocalB(Triangle tr, int tNum)
{
	double koeff = fabs(ComputeDet(tr)) / 24.0;

	localB[0] = koeff * (2.0 * function(tr.v1, tr.area, tNum) + function(tr.v2, tr.area, tNum) + function(tr.v3, tr.area, tNum));
	localB[1] = koeff * (function(tr.v1, tr.area, tNum) + 2.0 * function(tr.v2, tr.area, tNum) + function(tr.v3, tr.area, tNum));
	localB[2] = koeff * (function(tr.v1, tr.area, tNum) + function(tr.v2, tr.area, tNum) + 2.0 * function(tr.v3, tr.area, tNum));
}

void FEM::ComputeGlobalMs(int tNum)
{
	for (int r = 0; r < areasNum; r++)
	{
		Triangle currTr = triangles[r];
		ComputeLocalG(currTr);
		ComputeLocalM(currTr);
		ComputeLocalB(currTr, tNum);
		int globalBasis[3] = { currTr.v1, currTr.v2, currTr.v3 };
		for (int i = 0; i < 3; i++)
		{
			b0[globalBasis[i]] += localB[i];
			for (int j = 0; j < 3; j++) {
				AddToGlobalG(globalBasis[i], globalBasis[j], G[i][j]);
				AddToGlobalM(globalBasis[i], globalBasis[j], M[i][j]);
			}
		}
	}
}
void FEM::ComputeGlobalB(double dt0, double dt1, double dt2, double dt3, double dt4, double dt5)
{
	vector<double> temp[6];
	for (int i = 0; i < 6; i++)
		temp[i].resize(N);

	double hi_C3 = -2 * (dt0 + dt1) / (dt2 * dt4 * dt5) * f_hi();
	double hi_C2 = 2 * (dt0 + dt2) / (dt1 * dt3 * dt5) * f_hi();
	double hi_C1 = -2 * (dt1 + dt2) / (dt0 * dt3 * dt4) * f_hi();

	double sigma_C3 = -(dt0 * dt1) / (dt2 * dt4 * dt5) * f_sigma();
	double sigma_C2 = (dt0 * dt2) / (dt1 * dt3 * dt5) * f_sigma();
	double sigma_C1 = -(dt1 * dt2) / (dt0 * dt3 * dt4) * f_sigma();


	for (int i = 0; i < N; i++)
	{
		temp[0][i] = hi_C3 * diM[i] * q3[i];
		for (int k = ig[i]; k < ig[i + 1]; k++)
		{
			int j = jg[k];
			temp[0][i] += hi_C3 * gglM[k] * q3[j];
			temp[0][j] += hi_C3 * gguM[k] * q3[i];
		}
	}


	for (int i = 0; i < N; i++)
	{
		temp[1][i] = hi_C2 * diM[i] * q2[i];
		for (int k = ig[i]; k < ig[i + 1]; k++)
		{
			int j = jg[k];
			temp[1][i] += hi_C2 * gglM[k] * q2[j];
			temp[1][j] += hi_C2 * gguM[k] * q2[i];
		}
	}

	for (int i = 0; i < N; i++)
	{
		temp[2][i] = hi_C1 * diM[i] * q1[i];
		for (int k = ig[i]; k < ig[i + 1]; k++)
		{
			int j = jg[k];
			temp[2][i] += hi_C1 * gglM[k] * q1[j];
			temp[2][j] += hi_C1 * gguM[k] * q1[i];
		}
	}

	for (int i = 0; i < N; i++)
	{
		temp[3][i] = sigma_C3 * diM[i] * q3[i];
		for (int k = ig[i]; k < ig[i + 1]; k++)
		{
			int j = jg[k];
			temp[3][i] += sigma_C3 * gglM[k] * q3[j];
			temp[3][j] += sigma_C3 * gguM[k] * q3[i];
		}
	}

	for (int i = 0; i < N; i++)
	{
		temp[4][i] = sigma_C2 * diM[i] * q2[i];
		for (int k = ig[i]; k < ig[i + 1]; k++)
		{
			int j = jg[k];
			temp[4][i] += sigma_C2 * gglM[k] * q2[j];
			temp[4][j] += sigma_C2 * gguM[k] * q2[i];
		}
	}

	for (int i = 0; i < N; i++)
	{
		temp[5][i] = sigma_C1 * diM[i] * q1[i];
		for (int k = ig[i]; k < ig[i + 1]; k++)
		{
			int j = jg[k];
			temp[5][i] += sigma_C1 * gglM[k] * q1[j];
			temp[5][j] += sigma_C1 * gguM[k] * q1[i];
		}
	}


	for (int i = 0; i < N; i++)
	{
		b[i] = b0[i];
		for (int j = 0; j < 6; j++)
			b[i] -= temp[j][i];
	}
}

void FEM::ComputePortrait()
{
	ig.resize(N + 1);
	int* list[2]{};
	list[0] = new int[2 * N * (N - 2)];
	list[1] = new int[2 * N * (N - 2)];
	int* listbeg = new int[N];

	int listsize = -1;
	for (int i = 0; i < N; i++)
		listbeg[i] = -1;
	for (int ielem = 0; ielem < areasNum; ielem++)
	{
		for (int i = 0; i < 3; i++)
		{
			int k = GetGlobalNum(triangles[ielem], i);
			for (int j = i + 1; j < 3; j++)
			{
				int ind1 = k;
				int ind2 = GetGlobalNum(triangles[ielem], j);
				if (ind2 < ind1) {
					ind1 = ind2;
					ind2 = k;
				}
				int iaddr = listbeg[ind2];
				if (iaddr == -1) {
					listsize++;
					listbeg[ind2] = listsize;
					list[0][listsize] = ind1;
					list[1][listsize] = -1;
				}
				else {
					while (list[0][iaddr] < ind1 && list[1][iaddr] > 0)
						iaddr = list[1][iaddr];

					if (list[0][iaddr] > ind1) {
						listsize++;
						list[0][listsize] = list[0][iaddr];
						list[1][listsize] = list[1][iaddr];
						list[0][iaddr] = ind1;
						list[1][iaddr] = listsize;
					}
					else {
						if (list[0][iaddr] < ind1) {
							listsize++;
							list[1][iaddr] = listsize;
							list[0][listsize] = ind1;
							list[1][listsize] = -1;
						}
					}
				}
			}
		}
	}

	jg.resize(listsize + 1);
	ig[0] = 0;
	for (int i = 0; i < N; i++)
	{
		ig[i + 1] = ig[i];
		int iaddr = listbeg[i];
		while (iaddr != -1) {
			jg[ig[i + 1]] = list[0][iaddr];
			ig[i + 1]++;
			iaddr = list[1][iaddr];
		}
	}
	delete[] list[0];
	delete[] list[1];
	delete[] listbeg;
}

void FEM::ComputeBorderCond(int tNum)
{

	const double localA[2][2] = { {2.0, 1.0}, {1.0, 2.0} };
	for (int i = 0; i < thirdBound.size(); i++)
	{
		ThirdBound temp = thirdBound[i];
		double koef = (((f_beta(temp.v1, temp.betaAreaNum) + f_beta(temp.v2, temp.betaAreaNum)) / 2.0) * ComputeMesG(temp.v1, temp.v2)) / 6.0;
		b[temp.v1] += koef * (2 * u_beta(temp.v1, temp.UbetaAreaNum) + u_beta(temp.v2, temp.UbetaAreaNum));
		b[temp.v2] += koef * (u_beta(temp.v1, temp.UbetaAreaNum) + 2 * u_beta(temp.v2, temp.UbetaAreaNum));

		int globalBasis[2] = { temp.v1, temp.v2 };
		for (int i = 0; i < 2; i++)
		{
			for (int j = 0; j < 2; j++)
				AddToGlobalA(globalBasis[i], globalBasis[j], localA[i][j] * koef);
		}
	}

	for (int i = 0; i < secondBound.size(); i++)
	{
		SecondBound temp = secondBound[i];
		double koef = ComputeMesG(temp.v1, temp.v2) / 6.0;
		double t1 = koef * (2 * theta(temp.v1, temp.areaNum) + theta(temp.v2, temp.areaNum));
		b[temp.v1] += koef * (2 * theta(temp.v1, temp.areaNum) + theta(temp.v2, temp.areaNum));
		b[temp.v2] += koef * (theta(temp.v1, temp.areaNum) + 2 * theta(temp.v2, temp.areaNum));
	}

	for (int i = 0; i < firstBound.size(); i++)
	{
		FirstBound temp = firstBound[i];
		b[temp.v] = Ug(temp.v, tNum) * 1e+20;

		diA[temp.v] += 1e+20;
	}
}

void FEM::AddToGlobalA(int i, int j, double add)
{
	if (i == j)
		diA[i] += add;
	else if (i < j) {
		int ind;
		for (ind = ig[j]; ind < ig[j + 1]; ind++)
		{
			if (jg[ind] == i)
				break;
		}
		gguA[ind] += add;
	}
	else {
		int ind;
		for (ind = ig[i]; ind < ig[i + 1]; ind++)
		{
			if (jg[ind] == j)
				break;
		}
		gglA[ind] += add;
	}
}

void FEM::AddToGlobalG(int i, int j, double add)
{
	if (i == j)
		diG[i] += add;
	else if (i < j) {
		int ind;
		for (ind = ig[j]; ind < ig[j + 1]; ind++)
		{
			if (jg[ind] == i)
				break;
		}
		gguG[ind] += add;
	}
	else {
		int ind;
		for (ind = ig[i]; ind < ig[i + 1]; ind++)
		{
			if (jg[ind] == j)
				break;
		}
		gglG[ind] += add;
	}
}

void FEM::AddToGlobalM(int i, int j, double add)
{
	if (i == j)
		diM[i] += add;
	else if (i < j) {
		int ind;
		for (ind = ig[j]; ind < ig[j + 1]; ind++)
		{
			if (jg[ind] == i)
				break;
		}
		gguM[ind] += add;
	}
	else {
		int ind;
		for (ind = ig[i]; ind < ig[i + 1]; ind++)
		{
			if (jg[ind] == j)
				break;
		}
		gglM[ind] += add;
	}
}
void FEM::PrintAnswer()
{
	for (int i = 0; i < N; i++)
		printf_s("%.14lf\n", q[i]);
}


double FEM::ComputeNorm(vector<double> resQ, int tNum)
{
	double res = 0;
	for (int r = 0; r < triangles.size(); r++)
	{
		Triangle curTri = triangles[r];
		double x0 = points[curTri.v1].x;
		double x1 = points[curTri.v2].x;
		double x2 = points[curTri.v3].x;

		double y0 = points[curTri.v1].y;
		double y1 = points[curTri.v2].y;
		double y2 = points[curTri.v3].y;

		double x = (x0 + x1 + x2) / 3.0;
		double y = (y0 + y1 + y2) / 3.0;
		double J = abs(ComputeDet(curTri));
		double f = std::pow(Uq(x, y, curTri, resQ) - Ug(x, y, timeLine[tNum]), 2.0);
		res += 0.5 * J * f;
	}
	return sqrt(res);
}

int FEM::GetGlobalNum(Triangle tr, int i)
{
	switch (i)
	{
	case 0:
		return tr.v1;
	case 1:
		return tr.v2;
	case 2:
		return tr.v3;
	default:
		return NAN;
	}
}


double FEM::ComputeMesG(int v1, int v2)
{
	double x = points[v1].x - points[v2].x;
	double y = points[v1].y - points[v2].y;
	return sqrt(x * x + y * y);
}

double FEM::ComputeDet(Triangle tr)
{
	return (points[tr.v2].x - points[tr.v1].x) * (points[tr.v3].y - points[tr.v1].y) - (points[tr.v3].x - points[tr.v1].x) * (points[tr.v2].y - points[tr.v1].y);
}

void FEM::AllocateMemory()
{
	diA.resize(N);
	diM.resize(N);
	diG.resize(N);
	b.resize(N);
	b0.resize(N);

	gglA.resize(ig[N] - ig[0]);
	gguA.resize(ig[N] - ig[0]);
	gglM.resize(ig[N] - ig[0]);
	gguM.resize(ig[N] - ig[0]);
	gglG.resize(ig[N] - ig[0]);
	gguG.resize(ig[N] - ig[0]);
}



void FEM::ClearMatrices()
{
	fill(diA.begin(), diA.end(), 0);
	fill(diM.begin(), diM.end(), 0);
	fill(diG.begin(), diG.end(), 0);
	fill(b0.begin(), b0.end(), 0);
	fill(b.begin(), b.end(), 0);

	fill(gglA.begin(), gglA.end(), 0);
	fill(gguA.begin(), gguA.end(), 0);
	fill(gglM.begin(), gglM.end(), 0);
	fill(gguM.begin(), gguM.end(), 0);
	fill(gglG.begin(), gglG.end(), 0);
	fill(gguG.begin(), gguG.end(), 0);
}


double FEM::Uq(double x, double y, Triangle tri, vector<double> resQ)
{
	double res = 0.0;

	double x0 = points[tri.v1].x;
	double x1 = points[tri.v2].x;
	double x2 = points[tri.v3].x;

	double y0 = points[tri.v1].y;
	double y1 = points[tri.v2].y;
	double y2 = points[tri.v3].y;

	auto S = [&](double x, double y, Point vert1, Point vert2) -> double {
		return abs((vert2.x - vert1.x) * (y - vert1.y) - (x - vert1.x) * (vert2.y - vert1.y));
		};

	double detD = abs(ComputeDet(tri));
	double L1 = (S(x, y, points[tri.v2], points[tri.v3])) / detD;
	double L2 = (S(x, y, points[tri.v3], points[tri.v1])) / detD;
	double L3 = (S(x, y, points[tri.v1], points[tri.v2])) / detD;

	res += resQ[tri.v1] * L1;
	res += resQ[tri.v2] * L2;
	res += resQ[tri.v3] * L3;

	return res;
}