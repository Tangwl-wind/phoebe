#ifndef INTERACTION_PHMAG_H
#define INTERACTION_PHMAG_H

#include <complex>
#include <functional>
#include <memory>

#include "eigen.h"

class InteractionPhMagJ;

/** Minimal interaction wrapper for phonon–magnon scattering.
 *
 * The class delegates the actual evaluation of matrix elements to user
 * provided functors so domain-specific formulas can be injected without
 * changing the BTE infrastructure. Each functor receives the phonon wavevector
 * and the two magnon wavevectors involved in the transition together with the
 * corresponding eigenvectors and returns |g|^2 values arranged as a
 * (nbPhonon, nbMagnonIn, nbMagnonOut) tensor.
 */
class InteractionPhMag {
 public:
  enum class Process {
    absorption1 = 1,
    absorption2 = 2,
    absorption3 = 3,
    emission4 = 4,
    emission5 = 5,
    emission6 = 6
  };

  using CouplingFunction = std::function<Eigen::Tensor<double, 3>(
      const Eigen::Vector3d &, const Eigen::Vector3d &, const Eigen::Vector3d &,
      const Eigen::MatrixXcd &, const Eigen::MatrixXcd &, const Eigen::MatrixXcd &)>;
  using PairCouplingFunction = std::function<Eigen::Tensor<double, 3>(
      const Eigen::Vector3d &, const Eigen::Vector3d &, const Eigen::Vector3d &,
      const Eigen::MatrixXcd &, const Eigen::MatrixXcd &, const Eigen::MatrixXcd &)>;

  InteractionPhMag() = default;
  InteractionPhMag(CouplingFunction absorptionFun, CouplingFunction emissionFun,
                   PairCouplingFunction pairCreationFun = nullptr,
                   PairCouplingFunction pairAnnihilationFun = nullptr);

  void setThirdOrderCoupling(std::shared_ptr<InteractionPhMagJ> coupling);

  /**
   * Returns the squared coupling tensors for phonon absorption (magnon gains a
   * phonon) and emission (magnon loses a phonon).
   */
  std::pair<Eigen::Tensor<double, 3>, Eigen::Tensor<double, 3>>
  getCouplingsSquared(const Eigen::Vector3d &qPh, const Eigen::Vector3d &kIn,
                      const Eigen::Vector3d &kAbs, const Eigen::Vector3d &kEm,
                      const Eigen::MatrixXcd &phEigenvectors,
                      const Eigen::MatrixXcd &magInEigenvectors,
                      const Eigen::MatrixXcd &magAbsEigenvectors,
                      const Eigen::MatrixXcd &magEmEigenvectors);

  /**
   * Returns the squared coupling tensors for phonon decay into two magnons and
   * the reverse (two-magnon recombination).
   */
  std::pair<Eigen::Tensor<double, 3>, Eigen::Tensor<double, 3>>
  getPairCouplingsSquared(const Eigen::Vector3d &qPh,
                          const Eigen::Vector3d &kMag1,
                          const Eigen::Vector3d &kMag2,
                          const Eigen::MatrixXcd &phEigenvectors,
                          const Eigen::MatrixXcd &mag1Eigenvectors,
                          const Eigen::MatrixXcd &mag2Eigenvectors);

  bool hasPairCouplings() const {
    return pairCreationFunction || pairAnnihilationFunction;
  }

  static std::complex<double> combineThirdOrderCoefficient(
      Process process, const std::complex<double> &jxx,
      const std::complex<double> &jxy, const std::complex<double> &jyx,
      const std::complex<double> &jyy);

 private:
  CouplingFunction absorptionFunction = nullptr;
  CouplingFunction emissionFunction = nullptr;
  PairCouplingFunction pairCreationFunction = nullptr;
  PairCouplingFunction pairAnnihilationFunction = nullptr;
  std::shared_ptr<InteractionPhMagJ> jCoupling;
};

#endif
