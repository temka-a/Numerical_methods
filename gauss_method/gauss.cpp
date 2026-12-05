#include <iostream>
#include <vector>
#include <iomanip>
#include <utility>
#include <numeric>

void print_matrix(const std::vector<std::vector<double>>& matrix, const std::vector<double>& B, int32_t n)
{
	for (int32_t i = 0; i < n; ++i)
	{
		for (int32_t j = 0; j < n; ++j)
		{
			std::cout << std::setw(10) << std::left << matrix[i][j];
		}
		std::cout << "| " << B[i] << std::endl;
	}
}

std::vector<std::vector<double>> build_Gilbert_matrix(int32_t n, std::vector<std::vector<double>>& matrix)
{
	for (int32_t i = 0; i < n; ++i)
	{
		for (int32_t j = 0; j < n; ++j)
		{
			matrix[i][j] = 1.0 / (i + j + 1);
		}
	}
	return matrix;
}

std::vector<double> build_B(int32_t n, std::vector<double>& B, std::vector<double>& solution, std::vector<std::vector<double>>& matrix)
{
	for (int32_t i = 0; i < n; ++i)
	{
		for (int32_t j = 0; j < n; ++j)
		{
			B[i] += solution[j] * matrix[i][j];
		}
	}
	return B;
}

std::vector<double> build_backward_process(std::vector<double>& new_solution, std::vector<double>& B, std::vector<std::vector<double>>& matrix, int32_t n)
{
	for (int32_t i = n - 1; i >= 0; --i)
	{
		double sum = 0.0;
		for (int32_t j = i + 1; j < n; ++j)
		{
			sum += matrix[i][j] * new_solution[j];
		}
		new_solution[i] = (B[i] - sum) / matrix[i][i];
	}
	return new_solution;
}

std::pair<std::vector<std::vector<double>>, std::vector<double>> build_forward_process(std::vector<double>& B, std::vector<std::vector<double>>& matrix, int32_t n)
{
	for (int32_t i = 0; i < n; ++i)
	{
		double diagonal_element = matrix[i][i];
		for (int32_t j = i; j < n; ++j)
		{
			matrix[i][j] /= diagonal_element;
		}
		B[i] /= diagonal_element;
		if (i < n - 1)
		{
			for (int32_t t = i; t < n - 1; ++t)
			{
				double del = matrix[t + 1][i];
				for (int32_t k = i; k < n; ++k)
				{
					matrix[t + 1][k] -= matrix[i][k] * del;
				}
				B[t + 1] -= B[i] * del;
			}
		}
	}
	return { matrix, B };
}

void calculateNormas(std::vector<double>& new_solution, int32_t n)
{
	std::vector<double> difference(n, 0);
	for (int32_t i = 0; i < n; ++i)
	{
		difference[i] = std::abs(new_solution[i] - 1.0);
	}
	std::vector<double> normas(3, 0);
	for (int32_t i = 0; i < n; ++i)
	{
		if (normas[0] < difference[i])
		{
			normas[0] = difference[i];
		}
		normas[1] += difference[i];
		normas[2] += difference[i] * difference[i];
	}
	normas[2] = std::sqrt(normas[2]);
	std::cout << "\nCube norme = " << normas[0];
	std::cout << "\nOctaedre norme = " << normas[1];
	std::cout << "\nSphere norme = " << normas[2];
}

int main()
{
	int32_t n;
	std::cout << "Enter n:\n";
	std::cin >> n;
	std::vector<std::vector<double>> matrix(n, std::vector<double>(n));
	matrix = build_Gilbert_matrix(n, matrix);
	std::vector<double> solution(n);
	std::cout << "Enter solution:\n";
	for (int32_t i = 0; i < n; ++i)
	{
		std::cin >> solution[i];
	}
	std::vector<double> B(n, 0);
	B = build_B(n, B, solution, matrix);
	std::cout << "\nAx=b:\n";
	print_matrix(matrix, B, n);
	std::vector<double> new_solution(n);
	auto result_forward_process = build_forward_process(B, matrix, n);
	matrix = result_forward_process.first;
	B = result_forward_process.second;
	std::cout << "\nMatrix with 1:\n";
	print_matrix(matrix, B, n);
	for (int32_t i = n - 1; i >= 0; --i)
	{
		double sum = 0.0;
		for (int32_t j = i + 1; j < n; ++j)
		{
			sum += matrix[i][j] * new_solution[j];
		}
		new_solution[i] = B[i] - sum;
	}
	std::cout << "\nNew solution: ";
	for (int32_t i = 0; i < n; ++i)
	{
		std::cout << new_solution[i] << " ";
	}
	calculateNormas(new_solution, n);
	return 0;
}
