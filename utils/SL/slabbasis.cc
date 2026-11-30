// Tabulate EXP's slab Sturm-Liouville basis (SLGridSlab, as used by
// SlabSL and the slab user modules) at predetermined heights, for
// comparison with Orbit's basis via compare_slab_basis.py (Orbit
// Response/disp1d).
//
// The heights are z_i = zfrac*zmax*(-1 + 2 i/(nz-1)), i = 0..nz-1, the
// same formula as Orbit's Response/disp1d/slabbasis.  Output: a CSV
// file with a '#' header (code, parameters, eigenvalues) and columns
//     z, pot_0..pot_{nmax-1}, dens_0.., force_0..
//
// The SLGridSlab set-up mirrors UserSlabOU::initialize (ZBEG = 0,
// ZEND = 0.1, H = hslab).  Use the same hslab, zmax, nmaxz, ngrid,
// type and coordinate map as in the simulation YAML.
//
// Usage: slabbasis --hslab 0.159155 --zmax 1.59155 --nmax 20 --kx 1 -o exp_basis.csv

#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <string>

#include <Eigen/Dense>

#include "cxxopts.H"
#include "SLGridMP2.H"

int main(int argc, char** argv)
{
  double h = 0.159154943, zmax = 1.59154943, zfrac = 0.95, L = 1.0, zend = 0.1;
  int nmax = 20, ngrid = 2000, kx = 1, ky = 0, nz = 101;
  std::string type = "isothermal", cmap = "linear", outfile = "exp_basis.csv", cachefile;

  cxxopts::Options options(argv[0], "Tabulate EXP's slab SL basis at fixed heights");
  options.add_options()
    ("h,help", "Print help")
    ("H,hslab", "Scale height (YAML hslab)",
     cxxopts::value<double>(h)->default_value("0.159154943"))
    ("Z,zmax", "Maximum height of the SL grid (YAML zmax)",
     cxxopts::value<double>(zmax)->default_value("1.59154943"))
    ("N,nmax", "Number of vertical basis functions (YAML nmaxz)",
     cxxopts::value<int>(nmax)->default_value("20"))
    ("g,ngrid", "Number of SL grid points (YAML ngrid)",
     cxxopts::value<int>(ngrid)->default_value("2000"))
    ("kx", "x wave number index", cxxopts::value<int>(kx)->default_value("1"))
    ("ky", "y wave number index", cxxopts::value<int>(ky)->default_value("0"))
    ("L", "Periodic box size (SLGridSlab::L)", cxxopts::value<double>(L)->default_value("1.0"))
    ("zend", "Potential offset ZEND (UserSlabOU uses 0.1)",
     cxxopts::value<double>(zend)->default_value("0.1"))
    ("type", "Slab model for the SL weight: isothermal, parabolic, uniform, cosine",
     cxxopts::value<std::string>(type)->default_value("isothermal"))
    ("cmap", "Coordinate map: linear, tanh, sech",
     cxxopts::value<std::string>(cmap)->default_value("linear"))
    ("nz", "Number of tabulation heights", cxxopts::value<int>(nz)->default_value("101"))
    ("zfrac", "Heights span [-zfrac*zmax, zfrac*zmax]",
     cxxopts::value<double>(zfrac)->default_value("0.95"))
    ("o,output", "Output CSV file", cxxopts::value<std::string>(outfile))
    ("cache", "Read/write this HDF5 basis cache (shared Orbit/EXP v1.1 schema); default: always recompute",
     cxxopts::value<std::string>(cachefile));

  auto result = options.parse(argc, argv);
  if (result.count("help")) { std::cout << options.help() << std::endl; return 0; }

  SLGridSlab::mpi   = 0;
  SLGridSlab::cache = cachefile.size() ? 1 : 0;	// default: always compute
  SLGridSlab::ZBEG  = 0.0;
  SLGridSlab::ZEND  = zend;
  SLGridSlab::H     = h;
  SLGridSlab::L     = L;

  int kmax = std::max({kx, ky, 1});
  SLGridSlab grid(kmax, nmax, ngrid, zmax,
		  cachefile.size() ? cachefile : std::string(".slabbasis_cache"), cmap, type);

  std::ofstream out(outfile);
  out << "# slab basis table\n"
      << "# code: EXP (exputil SLGridMP2 SLGridSlab, UserSlabOU set-up)\n"
      << "# type: " << type << "\n# cmap: " << cmap << "\n"
      << std::setprecision(17)
      << "# h: " << h << "\n# zmax: " << zmax << "\n# nmax: " << nmax
      << "\n# ngrid: " << ngrid << "\n# kx: " << kx << "\n# ky: " << ky
      << "\n# Lx: " << L << "\n# Ly: " << L << "\n# zend: " << zend
      << "\n# nz: " << nz << "\n# zfrac: " << zfrac << "\n";
  out << "# eigenvalues:";
  for (int n=0; n<nmax; n++) out << " " << grid.eigenvalue(kx, ky, n);
  out << "\n";

  out << "z";
  for (const char* q : {"pot", "dens", "force"})
    for (int n=0; n<nmax; n++) out << "," << q << n;
  out << "\n";

  Eigen::VectorXd p(nmax), d(nmax), f(nmax);
  for (int i=0; i<nz; i++) {
    double z = zfrac*zmax*(-1.0 + 2.0*i/(nz - 1));
    grid.get_pot  (p, z, kx, ky);
    grid.get_dens (d, z, kx, ky);
    grid.get_force(f, z, kx, ky);
    out << z;
    for (int n=0; n<nmax; n++) out << "," << p(n);
    for (int n=0; n<nmax; n++) out << "," << d(n);
    for (int n=0; n<nmax; n++) out << "," << f(n);
    out << "\n";
  }

  std::cout << "slabbasis (EXP): wrote <" << outfile << ">" << std::endl;
  return 0;
}
