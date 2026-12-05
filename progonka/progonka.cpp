#include <iostream>
#include <vector>
#include <cmath>

void build_forward_process(int32_t n, double h, std::vector<double>& X, std::vector<double>& alpha, std::vector<double>& betta,
	std::vector<double>& B, std::vector<double>& F, std::vector<double>& C)
{
	for (int32_t i = 1; i < n; ++i)
	{
		B[i] = 1.0 - X[i] * h;
		F[i] = h * h * (X[i] * X[i] - 4.0);
		C[i] = 2.0 - (X[i] * h) - (h * h);
	}
	alpha[1] = B[0] / C[0];
	betta[1] = F[0] / C[0];
	double denominator;
	for (int32_t i = 1; i < n; ++i)
	{
		denominator = C[i] - alpha[i];
		alpha[i + 1] = B[i] / denominator;
		betta[i + 1] = (F[i] + betta[i]) / denominator;
	}
}

void build_backward_process(int32_t n, std::vector<double>& Y, std::vector<double>& alpha, std::vector<double>& betta)
{
	for (int32_t i = n - 1; i > 0; --i)
	{
		Y[i] = alpha[i + 1] * Y[i + 1] + betta[i + 1];
	}
}

void print_result(int32_t n, std::vector<double>& X, std::vector<double>& Y)
{
	std::cout << "New solution: ";
	for (int32_t i = 0; i <= n; ++i)
	{
		std::cout << Y[i] << " ";
	}
	std::cout << "\nReal solution: ";
	for (int32_t i = 0; i <= n; ++i)
	{
		std::cout << (X[i] * X[i] + 2) << " ";
	}
	double cubic_norm = 0.0;
	double sum_sphere = 0.0;
	double sum_octahedron = 0.0;
	for (int32_t i = 0; i <= n; ++i)
	{
		double diff = std::abs(Y[i] - (X[i] * X[i] + 2));
		if (diff > cubic_norm)
		{
			cubic_norm = diff;
	    }
		sum_octahedron += diff;
		sum_sphere += diff * diff;
	}
	std::cout << "\nCubic norm of the deviation vector: " << cubic_norm;
	std::cout << "\nSphere norm of the deviation vector: " << std::sqrt(sum_sphere);
	std::cout << "\nOctahedron norm of the deviation vector: " << sum_octahedron;
}

int main()
{
	int32_t n;
	std::cout << "enter n:\n";
	std::cin >> n;
	std::vector<double> C(n);
	std::vector<double> B(n);
	double a = 1.0;
	std::vector<double> F(n+1);
	std::vector<double> alpha(n + 1);
	std::vector<double> betta(n + 1);
	double h = 1.0 / n;
	std::vector<double> Y(n + 1);
	std::vector<double> X(n + 1);
	for (int32_t i = 0; i <= n; ++i)
	{
		X[i] = i * h;
	}
	Y[0] = 2;
	Y[n] = 3;
	C[0] = 1;
	B[0] = 0;
	F[0] = 2;
	build_forward_process(n, h, X, alpha, betta, B, F, C);
	build_backward_process(n, Y, alpha, betta);
	print_result(n, X, Y);
	return 0;
}
