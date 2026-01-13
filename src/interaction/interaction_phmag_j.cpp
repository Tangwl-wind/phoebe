#include "interaction_phmag_j.h"

#include <algorithm>
#include <fstream>
#include <sstream>

#include "constants.h"
#include "mpiHelper.h"
#include "utilities.h"

namespace {
int findIndexRow(Eigen::MatrixXd &cellPositions, Eigen::Vector3d &position) {
  int ir2 = -1;
  for (int i = 0; i < cellPositions.cols(); i++) {
    if ((position - cellPositions.col(i)).norm() < 1.e-12) {
      ir2 = i;
      return ir2;
    }
  }
  if (ir2 == -1) {
    Error("index not found");
  }
  return ir2;
}
}  // namespace

InteractionPhMagJ::InteractionPhMagJ(
    Crystal &crystal, Eigen::Tensor<std::complex<double>, 5> &J_,
    Eigen::MatrixXd &cellPositions2_, Eigen::MatrixXd &cellPositions3_,
    Eigen::Tensor<double, 3> &weights2_, Eigen::Tensor<double, 3> &weights3_)
    : crystal_(crystal),
      J(J_),
      cellPositions2(cellPositions2_),
      cellPositions3(cellPositions3_),
      weights2(weights2_),
      weights3(weights3_) {}

InteractionPhMagJ InteractionPhMagJ::parse(Context &context, Crystal &crystal) {
  auto fileName = context.getPhMagJFileName();
  if (fileName.empty()) {
    Error("phMagJFileName is empty");
  }

  std::ifstream infile(fileName);
  if (!infile.is_open()) {
    Error("phMagJ file not found");
  }
  if (mpi->mpiHead()) {
    std::cout << "Reading in " + fileName + "." << std::endl;
  }

  std::string line;
  std::getline(infile, line);
  int numTriplets = std::stoi(line);

  Eigen::Tensor<std::complex<double>, 4> jTensor(3, 3, 3, numTriplets);
  jTensor.setZero();
  Eigen::Tensor<double, 3> cellPositions(numTriplets, 2, 3);
  cellPositions.setZero();
  Eigen::Tensor<int, 2> displacedAtoms(numTriplets, 3);
  displacedAtoms.setZero();

  for (int i = 0; i < numTriplets; i++) {
    std::getline(infile, line);
    std::getline(infile, line);

    std::getline(infile, line);
    std::istringstream iss(line);
    std::string item;
    int j = 0;
    while (iss >> item) {
      cellPositions(i, 0, j) = std::stod(item) / distanceBohrToAng;
      j++;
    }

    std::getline(infile, line);
    std::istringstream iss2(line);
    j = 0;
    while (iss2 >> item) {
      cellPositions(i, 1, j) = std::stod(item) / distanceBohrToAng;
      j++;
    }

    std::getline(infile, line);
    std::istringstream iss3(line);
    j = 0;
    int i0;
    while (iss3 >> i0) {
      displacedAtoms(i, j) = i0 - 1;
      j++;
    }

    int i1, i2, i3;
    double d4, d5;
    double conversion = pow(distanceBohrToAng, 3) / energyRyToEv;
    for (int a : {0, 1, 2}) {
      for (int b : {0, 1, 2}) {
        for (int c : {0, 1, 2}) {
          std::getline(infile, line);
          std::istringstream iss4(line);
          while (iss4 >> i1 >> i2 >> i3 >> d4 >> d5) {
            std::complex<double> val(d4, d5);
            jTensor(c, b, a, i) = val * conversion;
          }
        }
      }
    }
  }
  infile.close();

  int numAtoms = crystal.getNumAtoms();
  int numBands = numAtoms * 3;
  int nr2 = 0;
  int nr3 = 0;
  std::vector<Eigen::Vector3d> tmpCellPositions2, tmpCellPositions3;

  for (int it = 0; it < numTriplets; it++) {
    Eigen::Vector3d position2, position3;
    for (int ic : {0, 1, 2}) {
      position2(ic) = cellPositions(it, 0, ic);
      position3(ic) = cellPositions(it, 1, ic);
    }

    bool found2 = false;
    if (std::find(tmpCellPositions2.begin(), tmpCellPositions2.end(),
                  position2) != tmpCellPositions2.end()) {
      found2 = true;
    }
    bool found3 = false;
    if (std::find(tmpCellPositions3.begin(), tmpCellPositions3.end(),
                  position3) != tmpCellPositions3.end()) {
      found3 = true;
    }

    if (!found2) {
      tmpCellPositions2.push_back(position2);
      nr2++;
    }
    if (!found3) {
      tmpCellPositions3.push_back(position3);
      nr3++;
    }
  }

  Eigen::MatrixXd cellPositions2(3, nr2);
  Eigen::MatrixXd cellPositions3(3, nr3);
  cellPositions2.setZero();
  cellPositions3.setZero();
  for (int i = 0; i < nr2; i++) {
    cellPositions2.col(i) = tmpCellPositions2[i];
  }
  for (int i = 0; i < nr3; i++) {
    cellPositions3.col(i) = tmpCellPositions3[i];
  }

  Eigen::Tensor<std::complex<double>, 5> J(numBands, numBands, numBands, nr2, nr3);
  J.setZero();

  for (int it = 0; it < numTriplets; it++) {
    int ia1 = displacedAtoms(it, 0);
    int ia2 = displacedAtoms(it, 1);
    int ia3 = displacedAtoms(it, 2);

    Eigen::Vector3d position2, position3;
    for (int ic : {0, 1, 2}) {
      position2(ic) = cellPositions(it, 0, ic);
      position3(ic) = cellPositions(it, 1, ic);
    }

    int ir2 = findIndexRow(cellPositions2, position2);
    int ir3 = findIndexRow(cellPositions3, position3);

    for (int ic1 : {0, 1, 2}) {
      for (int ic2 : {0, 1, 2}) {
        for (int ic3 : {0, 1, 2}) {
          auto ind1 = compress2Indices(ia1, ic1, numAtoms, 3);
          auto ind2 = compress2Indices(ia2, ic2, numAtoms, 3);
          auto ind3 = compress2Indices(ia3, ic3, numAtoms, 3);

          J(ind1, ind2, ind3, ir3, ir2) = jTensor(ic3, ic2, ic1, it);
        }
      }
    }
  }

  Eigen::Tensor<double, 3> weights(nr2, numAtoms, numAtoms);
  weights.setConstant(1.);

  InteractionPhMagJ interaction(crystal, J, cellPositions2, cellPositions3,
                                weights, weights);
  return interaction;
}

Eigen::Tensor<double, 3> InteractionPhMagJ::getCouplingsSquared(
    InteractionPhMag::Process process, const Eigen::Vector3d &qPh,
    const Eigen::Vector3d &kMag1, const Eigen::Vector3d &kMag2,
    const Eigen::MatrixXcd &phEigenvectors,
    const Eigen::MatrixXcd &mag1Eigenvectors,
    const Eigen::MatrixXcd &mag2Eigenvectors) const {
  Eigen::Vector3d qPhCart = qPh;
  int numAtoms = crystal_.getNumAtoms();
  int numBands = numAtoms * 3;
  int nbPh = phEigenvectors.cols();
  int nbMag1 = mag1Eigenvectors.cols();
  int nbMag2 = mag2Eigenvectors.cols();

  Eigen::Tensor<double, 3> coupling(nbPh, nbMag1, nbMag2);
  coupling.setZero();

  int nr2 = cellPositions2.cols();
  int nr3 = cellPositions3.cols();

  for (int ibPh = 0; ibPh < nbPh; ++ibPh) {
    for (int ib1 = 0; ib1 < nbMag1; ++ib1) {
      for (int ib2 = 0; ib2 < nbMag2; ++ib2) {
        std::complex<double> total(0.0, 0.0);
        for (int ik = 0; ik < numAtoms; ++ik) {
          for (int mu = 0; mu < 3; ++mu) {
            int ind3 = compress2Indices(ik, mu, numAtoms, 3);
            std::complex<double> ePh = phEigenvectors(ind3, ibPh);
            for (int ii = 0; ii < numAtoms; ++ii) {
              int ind1x = compress2Indices(ii, 0, numAtoms, 3);
              int ind1y = compress2Indices(ii, 1, numAtoms, 3);
              std::complex<double> e1x = mag1Eigenvectors(ind1x, ib1);
              std::complex<double> e1y = mag1Eigenvectors(ind1y, ib1);
              for (int ij = 0; ij < numAtoms; ++ij) {
                int ind2x = compress2Indices(ij, 0, numAtoms, 3);
                int ind2y = compress2Indices(ij, 1, numAtoms, 3);
                std::complex<double> e2x = mag2Eigenvectors(ind2x, ib2);
                std::complex<double> e2y = mag2Eigenvectors(ind2y, ib2);

                std::complex<double> jxx(0.0, 0.0);
                std::complex<double> jxy(0.0, 0.0);
                std::complex<double> jyx(0.0, 0.0);
                std::complex<double> jyy(0.0, 0.0);
                for (int ir2 = 0; ir2 < nr2; ++ir2) {
                  Eigen::Vector3d r2 = cellPositions2.col(ir2);
                  for (int ir3 = 0; ir3 < nr3; ++ir3) {
                    Eigen::Vector3d r3 = cellPositions3.col(ir3);
                    double phaseArg = kMag2.dot(r2) + qPhCart.dot(r3);
                    std::complex<double> phase(0.0, phaseArg);
                    std::complex<double> factor = std::exp(phase);
                    jxx += J(ind1x, ind2x, ind3, ir3, ir2) * factor;
                    jxy += J(ind1x, ind2y, ind3, ir3, ir2) * factor;
                    jyx += J(ind1y, ind2x, ind3, ir3, ir2) * factor;
                    jyy += J(ind1y, ind2y, ind3, ir3, ir2) * factor;
                  }
                }

                std::complex<double> jxxEff = e1x * e2x * jxx;
                std::complex<double> jxyEff = e1x * e2y * jxy;
                std::complex<double> jyxEff = e1y * e2x * jyx;
                std::complex<double> jyyEff = e1y * e2y * jyy;

                std::complex<double> combined =
                    InteractionPhMag::combineThirdOrderCoefficient(
                        process, jxxEff, jxyEff, jyxEff, jyyEff);
                total += ePh * combined;
              }
            }
          }
        }
        coupling(ibPh, ib1, ib2) = std::norm(total);
      }
    }
  }

  return coupling;
}
