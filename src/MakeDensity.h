// Copyright @ Chun Shen 2022

#ifndef SRC_MAKEDENSITY_H_
#define SRC_MAKEDENSITY_H_

#include <string>
#include <vector>

#include "Glauber.h"
#include "pretty_ostream.h"

namespace MCGlb {

class MakeDensity {
  private:
    std::vector<std::vector<real>> QCD_string_output_arr_;
    std::vector<std::vector<real>> participantList_;
    pretty_ostream messager_;
    const int orderMax_ = 3;  // the maximum order of eccentricity
    int gridNx_, gridNy_, gridNeta_;
    double gridDx_, gridDy_, gridDeta_;
    double gridXSize_, gridYSize_, gridEtaSize_;
    double sigma_eta_, sigma_x_;
    double stringTransverseShiftFrac_;
    double baryonRestMass_ = 0.;          // [GeV], 0: no rest mass for baryons
    double electricChargeRestMass_ = 0.;  // [GeV], 0: off for electric charges

    //! Energies of the sources of one string row [GeV]: the string centre
    //! (C), the left and right remnants (L, R), and the point sources that
    //! carry the rest mass of the left and right baryon charges (BL, BR) and
    //! of the left and right electric charges (QL, QR).
    struct StringEnergies {
        double C, L, R;
        double point[4];  // BL, BR, QL, QR
    };

    //! Columns of the string row with the eta_s of the point sources in
    //! StringEnergies::point (eta_s_baryon_left/right, eta_s_Qe_left/right).
    static constexpr int pointEtaColumn_[4] = {19, 20, 27, 28};

    //! Split the energy of a string row into its sources. With
    //! baryonRestMass_ > 0, a baryon charge B with rapidity y_B takes up to
    //! |B| baryonRestMass_ cosh(y_B) from its own row: first from the remnant
    //! at its end, then from the string centre, then from the other remnant.
    //! With electricChargeRestMass_ > 0, an electric charge Q then takes up
    //! to |Q| electricChargeRestMass_ cosh(y_Q) from what is left of its row,
    //! in the same order (y_Q from electric_charge_rapidity).
    //! Nothing is taken from other rows, so the row's energy is unchanged.
    //! Each source is put at the eta_s of its charge and at the string's
    //! transverse position there (string_transverse_position).
    StringEnergies split_string_energy(const std::vector<real> &row) const;

    //! Momentum rapidity of the left (side 0) or right (side 1) electric
    //! charge of a string row. The row has only its eta_s; QCDString maps
    //! rapidity to eta_s linearly between the string ends, so this inverts
    //! that map with the row's (eta_s_left, y_l) and (eta_s_right, y_r).
    //! A charge at an end (FSElectricQFluctStringBreaking = 0, remnants) gets
    //! that end's y.
    double electric_charge_rapidity(
        const std::vector<real> &row, const int side) const;

    //! Transverse position [fm] of a string row's centre line at eta_s, where
    //! the energy profiles put the string's energy (x_perp, shifted toward
    //! the ends with stringTransverseShiftFrac_). The rest-mass sources of
    //! baryon and electric charges are put there, so a charge on a string
    //! is where the string's energy is.
    //! Remnant rows have x_perp = x_l = x_r.
    void string_transverse_position(
        const std::vector<real> &row, const double eta, double &xT,
        double &yT) const;

    //! Compute the eta_s profiles of a string (C) and of its left and right
    //! remnants (L, R) on the grid. The norms are the integrals over the full
    //! eta_s range of the string, which can extend beyond the grid.
    void compute_string_eta_profiles(
        const double eta_l, const double eta_r, const double y_l,
        const double y_r, std::vector<float> &feC_arr,
        std::vector<float> &feL_arr, std::vector<float> &feR_arr,
        double &feCNorm, double &feLNorm, double &feRNorm) const;

    //! Compute the Gaussian eta_s profile of a point source on the grid and
    //! its norm over the full eta_s range, which can extend beyond the grid.
    void compute_point_eta_profile(
        const double eta_c, std::vector<float> &f_arr, double &fNorm) const;

  public:
    MakeDensity() = default;
    ~MakeDensity() {};

    void set_QCD_string_output_arr(
        std::vector<std::vector<real>> QCD_string_output_arr) {
        QCD_string_output_arr_ = QCD_string_output_arr;
    }

    void setParticipantList(std::vector<std::vector<real>> participantList) {
        participantList_ = participantList;
    }

    void setGaussianWidths(double sigma_x, double sigma_eta) {
        sigma_x_ = sigma_x;
        sigma_eta_ = sigma_eta;
    }

    void setStringTransShiftFrac(double stringTransverseShiftFrac) {
        stringTransverseShiftFrac_ = stringTransverseShiftFrac;
    }

    //! Rest mass [GeV] per unit baryon charge in the energy profiles
    //! (0: off). See split_string_energy.
    void setBaryonRestMass(double baryonRestMass) {
        baryonRestMass_ = baryonRestMass;
    }

    //! Rest mass [GeV] per unit electric charge in the energy profiles
    //! (0: off). See split_string_energy.
    void setElectricChargeRestMass(double electricChargeRestMass) {
        electricChargeRestMass_ = electricChargeRestMass;
    }

    void set_1D_grid_info(int gridNx, double gridDx) {
        gridNx_ = gridNx;
        gridDx_ = gridDx;
        gridXSize_ = gridNx_ * gridDx_;
    }

    void set_1D_grid_info_eta(int gridNeta, double gridDeta) {
        gridNeta_ = gridNeta;
        gridDeta_ = gridDeta;
        gridEtaSize_ = gridNeta_ * gridDeta_;
    }

    void set_2D_grid_info(
        int gridNx, double gridDx, int gridNy, double gridDy) {
        gridNx_ = gridNx;
        gridDx_ = gridDx;
        gridXSize_ = gridNx_ * gridDx_;
        gridNy_ = gridNy;
        gridDy_ = gridDy;
        gridYSize_ = gridNy_ * gridDy_;
    }

    void set_2D_grid_info_etax(
        int gridNeta, double gridDeta, int gridNx, double gridDx) {
        gridNeta_ = gridNeta;
        gridDeta_ = gridDeta;
        gridEtaSize_ = gridNeta_ * gridDeta_;
        gridNx_ = gridNx;
        gridDx_ = gridDx;
        gridXSize_ = gridNx_ * gridDx_;
    }

    void set_3D_grid_info(
        int gridNx, double gridDx, int gridNy, double gridDy, int gridNeta,
        double gridDeta) {
        gridNx_ = gridNx;
        gridDx_ = gridDx;
        gridXSize_ = gridNx_ * gridDx_;
        gridNy_ = gridNy;
        gridDy_ = gridDy;
        gridYSize_ = gridNy_ * gridDy_;
        gridNeta_ = gridNeta;
        gridDeta_ = gridDeta;
        gridEtaSize_ = gridNeta_ * gridDeta_;
    }

    int getIdx3D(int i, int j, int k) const {
        return ((k * gridNx_ + i) * gridNy_ + j);
    }

    void output_netBaryon_eta_distribution(
        std::string filename, const int eventId,
        const int outputMode = 0) const;
    void output_netElectricCharges_eta_distribution(
        std::string filename, const int eventId,
        const int outputMode = 0) const;
    void output_energyDensity_eta_distribution(
        std::string filename, const int eventId,
        const int outputMode = 0) const;
    void output_energyDensity_xeta_distribution(
        std::string filename, const int eventId) const;
    void output_energyDensity_3d(
        std::string filenameHeader, const int eventId) const;
    void compute_energyDensity_3D_distribution(
        std::vector<float> &x_arr, std::vector<float> &y_arr,
        std::vector<float> &eta_arr, std::vector<float> &ed_arr) const;
    void computeTATB(
        std::vector<float> &x_arr, std::vector<float> &y_arr,
        std::vector<float> &TA_arr, std::vector<float> &TB_arr) const;

    void output_eccentricity(
        std::string filenameHeader, const int eventId,
        const int outputMode = 0) const;
    void outputTATBEccentricity(
        std::string filenameHeader, const int eventId) const;

    double compute_transverse_area() const;
};

};  // namespace MCGlb

#endif  // SRC_MAKEDENSITY_H_
