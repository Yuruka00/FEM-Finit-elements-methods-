using namespace std;

struct Point
{
	double x;
	double y;
};

struct Triangle
{
	int v1, v2, v3;
	int area;
};

struct FirstBound
{
	int v;
	int areaNum;
};

struct SecondBound
{
	int v1, v2;
	int areaNum;
};

struct ThirdBound
{
	int v1, v2;
	int betaAreaNum, UbetaAreaNum;
};

class FEM
{
public:
	// Array with vertices coords and array with triangles (finit elements) info //
	vector<Point> points;
	vector<Triangle> triangles;
	// ------------------------------------------------------------------------- //

	// - timeLine contains time values from t0 to t1                            //
	// - q current resolution vector                                            //
	// - q1, q2, q3 - resolution vectors at time moments t(j-1), t(j-2), t(j-3) //
	// - qs - resolution vectors for all time line                              //
	vector<double> timeLine;
	vector<double> q, errVec;
	vector<double> q1, q2, q3;
	vector<vector<double>> qarr;
	// ------------------------------------------------------------------------ //


	// Arrays with different types of boundary conditions //
	vector<FirstBound> firstBound;
	vector<SecondBound> secondBound;
	vector<ThirdBound> thirdBound;
	// -------------------------------------------------- //

	void Input();
	void Solve();
	void PrintAnswer();


private:
	int areasNum, N;
	vector<int> ig, jg;
	vector<double> gglA, gguA, diA, gglM, gguM, diM, gglG, gguG, diG, b, b0;
	double G[3][3]{};
	double M[3][3]{};
	double localB[3]{};
	const double M0[3][3] = { {2, 1, 1},
									  {1, 2, 1},
									  {1, 1, 2} };


	double Ug(int v, int tNum);
	double Ug(double x, double y, double t);
	double Uq(double x, double y, Triangle tr, vector<double> resQ);
	double ComputeAvrLambda(Triangle tr);
	double ComputeAvrSigma(Triangle tr);
	double ComputeDet(Triangle tr);
	double Alpha(Triangle tr, int k, int i);
	double ComputeMesG(int v1, int v2);
	double ComputeNorm(vector<double> resQ, int tNum);

	int GetGlobalNum(Triangle tr, int i);
	void ComputeLocalM(Triangle tr);
	void ComputeLocalG(Triangle tr);
	void ComputeLocalB(Triangle tr, int tNum);
	void ComputeGlobalMs(int tNum);
	void ComputeGlobalB(double dt0, double dt1, double dt2, double dt3, double dt4, double dt5);
	void ComputePortrait();

	void ComputeBorderCond(int tNum);

	void AddToGlobalA(int i, int j, double add);
	void AddToGlobalG(int i, int j, double add);
	void AddToGlobalM(int i, int j, double add);
	void AllocateMemory();
	void ClearMatrices();


	double function(int vert, int area, int tNum);
	double u_beta(int vert, int area);
	double theta(int vert, int area);

	double f_lambda();
	double f_beta(int vert, int area);
	double f_sigma();
	double f_hi();
};
