#ifndef INTERACTION_PHMAG_J_H
#define INTERACTION_PHMAG_J_H

#include <complex>

#include "context.h"
#include "crystal.h"
#include "eigen.h"
#include "interaction_phmag.h"

class InteractionPhMagJ {
 public:
  InteractionPhMagJ(Crystal &crystal, Eigen::Tensor<std::complex<double>, 5> &J,
                    Eigen::MatrixXd &cellPositions2,
                    Eigen::MatrixXd &cellPositions3,
                    Eigen::Tensor<double, 3> &weights2,
                    Eigen::Tensor<double, 3> &weights3);

  static InteractionPhMagJ parse(Context &context, Crystal &crystal);

  Eigen::Tensor<double, 3> getCouplingsSquared(
      InteractionPhMag::Process process, const Eigen::Vector3d &qPh,
      const Eigen::Vector3d &kMag1, const Eigen::Vector3d &kMag2,
      const Eigen::MatrixXcd &phEigenvectors,
      const Eigen::MatrixXcd &mag1Eigenvectors,
      const Eigen::MatrixXcd &mag2Eigenvectors) const;

  Eigen::Tensor<std::complex<double>, 5> &getCouplings() { return J; }
  const Eigen::Tensor<std::complex<double>, 5> &getCouplings() const { return J; }
  Eigen::MatrixXd &getCellPositions2() { return cellPositions2; }
  Eigen::MatrixXd &getCellPositions3() { return cellPositions3; }
  Eigen::Tensor<double, 3> &getWeights2() { return weights2; }
  Eigen::Tensor<double, 3> &getWeights3() { return weights3; }

 private:
  Crystal &crystal_;
  Eigen::Tensor<std::complex<double>, 5> J;
  Eigen::MatrixXd cellPositions2;
  Eigen::MatrixXd cellPositions3;
  Eigen::Tensor<double, 3> weights2;
  Eigen::Tensor<double, 3> weights3;
};

#endif
