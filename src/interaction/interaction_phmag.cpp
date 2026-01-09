#include "interaction_phmag.h"

#include <utility>

#include "interaction_phmag_j.h"

InteractionPhMag::InteractionPhMag(CouplingFunction absorptionFun,
                                   CouplingFunction emissionFun,
                                   PairCouplingFunction pairCreationFun,
                                   PairCouplingFunction pairAnnihilationFun)
    : absorptionFunction(std::move(absorptionFun)),
      emissionFunction(std::move(emissionFun)),
      pairCreationFunction(std::move(pairCreationFun)),
      pairAnnihilationFunction(std::move(pairAnnihilationFun)) {}

void InteractionPhMag::setThirdOrderCoupling(
    std::shared_ptr<InteractionPhMagJ> coupling) {
  jCoupling = std::move(coupling);
}

std::pair<Eigen::Tensor<double, 3>, Eigen::Tensor<double, 3>>
InteractionPhMag::getCouplingsSquared(const Eigen::Vector3d &qPh,
                                      const Eigen::Vector3d &kIn,
                                      const Eigen::Vector3d &kAbs,
                                      const Eigen::Vector3d &kEm,
                                      const Eigen::MatrixXcd &phEigenvectors,
                                      const Eigen::MatrixXcd &magInEigenvectors,
                                      const Eigen::MatrixXcd &magAbsEigenvectors,
                                      const Eigen::MatrixXcd &magEmEigenvectors) {
  Eigen::Tensor<double, 3> absorption;
  Eigen::Tensor<double, 3> emission;

  if (absorptionFunction) {
    absorption = absorptionFunction(qPh, kIn, kAbs, phEigenvectors,
                                    magInEigenvectors, magAbsEigenvectors);
  } else if (jCoupling) {
    absorption = jCoupling->getCouplingsSquared(Process::absorption1, qPh, kIn,
                                                 kAbs, phEigenvectors,
                                                 magInEigenvectors,
                                                 magAbsEigenvectors);
    absorption += jCoupling->getCouplingsSquared(Process::absorption2, qPh, kIn,
                                                  kAbs, phEigenvectors,
                                                  magInEigenvectors,
                                                  magAbsEigenvectors);
  }

  if (emissionFunction) {
    emission = emissionFunction(qPh, kIn, kEm, phEigenvectors,
                                magInEigenvectors, magEmEigenvectors);
  } else if (jCoupling) {
    emission = jCoupling->getCouplingsSquared(Process::emission4, qPh, kIn, kEm,
                                              phEigenvectors,
                                              magInEigenvectors,
                                              magEmEigenvectors);
    emission += jCoupling->getCouplingsSquared(Process::emission5, qPh, kIn, kEm,
                                               phEigenvectors,
                                               magInEigenvectors,
                                               magEmEigenvectors);
  }

  return std::make_pair(absorption, emission);
}

std::pair<Eigen::Tensor<double, 3>, Eigen::Tensor<double, 3>>
InteractionPhMag::getPairCouplingsSquared(
    const Eigen::Vector3d &qPh, const Eigen::Vector3d &kMag1,
    const Eigen::Vector3d &kMag2, const Eigen::MatrixXcd &phEigenvectors,
    const Eigen::MatrixXcd &mag1Eigenvectors,
    const Eigen::MatrixXcd &mag2Eigenvectors) {
  Eigen::Tensor<double, 3> creation;
  Eigen::Tensor<double, 3> annihilation;

  if (pairCreationFunction) {
    creation = pairCreationFunction(qPh, kMag1, kMag2, phEigenvectors,
                                    mag1Eigenvectors, mag2Eigenvectors);
  } else if (jCoupling) {
    creation = jCoupling->getCouplingsSquared(Process::absorption3, qPh, kMag1,
                                              kMag2, phEigenvectors,
                                              mag1Eigenvectors,
                                              mag2Eigenvectors);
  }

  if (pairAnnihilationFunction) {
    annihilation = pairAnnihilationFunction(qPh, kMag1, kMag2, phEigenvectors,
                                            mag1Eigenvectors, mag2Eigenvectors);
  } else if (jCoupling) {
    annihilation = jCoupling->getCouplingsSquared(Process::emission6, qPh, kMag1,
                                                  kMag2, phEigenvectors,
                                                  mag1Eigenvectors,
                                                  mag2Eigenvectors);
  }

  return std::make_pair(creation, annihilation);
}

std::complex<double> InteractionPhMag::combineThirdOrderCoefficient(
    Process process, const std::complex<double> &jxx,
    const std::complex<double> &jxy, const std::complex<double> &jyx,
    const std::complex<double> &jyy) {
  const std::complex<double> imag(0.0, 1.0);
  switch (process) {
    case Process::absorption1:
      return jxx - imag * jxy - imag * jyx - jyy;
    case Process::absorption2:
      return jxx + imag * jxy - imag * jyx + jyy;
    case Process::absorption3:
      return jxx - imag * jxy + imag * jyx + jyy;
    case Process::emission4:
      return jxx + imag * jxy + imag * jyx - jyy;
    case Process::emission5:
      return jxx + imag * jxy - imag * jyx + jyy;
    case Process::emission6:
      return jxx - imag * jxy + imag * jyx + jyy;
  }
  return jxx;
}
