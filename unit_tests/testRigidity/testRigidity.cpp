/*
 * testRigidity.cpp
 *
 * Projection of atomic forces on interatomic forces: the forces h_ij along the
 * bonds have to give back the atomic forces, R^T h = b.
 *
 * systems.data: neighborhoods of atoms in silicon taken from runs with a SNAP
 * and a MEAM model, with the normalized partial forces of the central atom.
 * They are well conditioned (rank 3n-6), but Eigen::BDCSVD (Eigen 3.4.0) returns
 * wrong decompositions of R^T R for them.
 */

#include "Rigidity.h"
#include "typedef.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>

int main()
{
	std::ifstream file("systems.data");
	int numberOfSystems= 0;
	if (!(file >> numberOfSystems)) MY_ERROR("Cannot read systems.data");

	double maxResidual= 0.0;
	for (int i_system= 0; i_system < numberOfSystems; ++i_system)
	{
		int numberOfParticles= 0;
		file >> numberOfParticles;
		MatrixXd coordinates(numberOfParticles,DIM);
		Eigen::VectorXd b(DIM*numberOfParticles);
		for (int i= 0; i < numberOfParticles; ++i)
		{
			for (int k= 0; k < DIM; ++k) file >> coordinates(i,k);
			for (int k= 0; k < DIM; ++k) file >> b(DIM*i+k);
		}
		if (!file) MY_ERROR("Cannot read systems.data");

		Rigidity rigidity(coordinates);
		const std::vector<double> hij= rigidity.project(b);
		const Eigen::VectorXd h= Eigen::Map<const Eigen::VectorXd>(hij.data(),hij.size());
		const double residual= (rigidity.matrixR.transpose()*h-b).norm()/b.norm();
		std::cout << "System " << i_system << ", " << numberOfParticles
		          << " particles: relative residual = " << residual << std::endl;
		maxResidual= std::max(maxResidual,residual);
	}

	// a particle without neighbors has no bonds
	MatrixXd single(1,DIM);
	single.setZero();
	if (!Rigidity(single).project(Eigen::VectorXd::Zero(DIM)).empty()) MY_ERROR("Bonds of a single particle");

	if (!(maxResidual < 1e-10)) MY_ERROR("The interatomic forces do not give the atomic forces");
	return 0;
}
