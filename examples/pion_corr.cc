// -*- C++ -*-
// #include "algorithms/SparseMatrix.h"
// #include "cartesian/Cartesian_base.h"
// #include "lattice/Lattice_peekpoke.h"
// #include "lattice/Lattice_reduction.h"
// #include "qcd/action/Action.h"
// #include "qcd/action/gauge/GaugeImplTypes.h"
// #include "simd/Simd.h"
// #include "util/Coordinate.h"

#include <Grid/Grid.h>
// #include <Grid/qcd/QCD.h>

#include <string>

using namespace std;
using namespace Grid;

typedef SpinColourMatrix Propagator;
typedef SpinColourVector Fermion;
typedef PeriodicGimplR GimplR;

// Laplacian Operator defination and implementation
template <class Gimpl, class Field>
class CovariantLaplacianCshift : public SparseMatrixBase<Field> {

public:
  INHERIT_GIMPL_TYPES(Gimpl);
  GridBase *grid;
  GaugeField U;

  CovariantLaplacianCshift(GaugeField &_U) : grid(_U.Grid()), U(_U) {};
  virtual GridBase *Grid(void) { return grid; }
  virtual void M(const Field &in, Field &out) {
    out = Zero();
    for (int mu = 0; mu < Nd - 1; mu++) {
      GaugeLinkField Umu = PeekIndex<LorentzIndex>(U, mu);
      out = out - Gimpl::CovShiftForward(Umu, mu, in);
      out = out - Gimpl::CovShiftBackward(Umu, mu, in);
      out = out + 2.0 * in;
    }
  };

  virtual void Mdag(const Field &in, Field &out) {
    M(in, out);
  }; // Laplacian is hermitian
  virtual void Mdiag(const Field &in, Field &out) {
    assert(0);
  }; // Unimplemented need only for multigrid
  virtual void Mdir(const Field &in, Field &out, int dir, int disp) {
    assert(0);
  }; // Unimplemented need only for multigrid
  virtual void MdirAll(const Field &in, std::vector<Field> &out) {
    assert(0);
  }; // Unimplemented need only for multigrid
};

// Use popint source
void PointSource(Coordinate &coor, LatticePropagator &source) {

  // Coordinate coor{0,0,0,0};

  source = Zero();
  Propagator kroncker;
  kroncker = 1.0;
  pokeSite(kroncker, source, coor);
}

// Write Gaussian Smearing
template <class Field>
void GaussianSmear(LatticeGaugeField &U, Field &unsmeared, Field &smeared) {
  typedef CovariantLaplacianCshift<GimplR, Field> Laplacian_t;
  Laplacian_t Laplacian(U);
  Integer Iterations = 40;
  Real width = 2.0;
  Real coeff = (width * width) / Real(4 * Iterations);

  Field tmp(U.Grid());
  smeared = unsmeared;

  for (int n = 0; n < Iterations; n++) {
    Laplacian.M(smeared, tmp);
    smeared = smeared - coeff * tmp;
    std::cout << "smear iter" << n << "\t" << norm2(smeared) << std::endl;
  }
}
void GaussianSource(Coordinate &site, LatticeGaugeField &U,
                    LatticePropagator &source) {
  LatticePropagator tmp(source.Grid());
  PointSource(site, source);
  std::cout << "GaussianSource Kronecker" << norm2(source) << std::endl;
  tmp = source;
  GaussianSmear(U, tmp, source);
  std::cout << "GaussianSource Smeared" << norm2(source) << std::endl;
}

// // Solver action
// template <class Action>
// void SolveWilson(Action &D, LatticePropagator &source,
//                  LatticePropagator &propagator) {
//   GridBase *UGrid =
//       D.GaugeGrid(); // Wilson is 4D, so GaugeGrid and FermionGrid are the same

//   // We only need 4D Lattice Fermions
//   typename Action::FermionField src(UGrid);
//   typename Action::FermionField result(UGrid);

//   // // Wilson solver setup
//   // ConjugateGradient<typename Action::FermionField> CG(1.0e-12, 10000);
//   // SchurRedBlackDiagTwoSolve<typename Action::FermionField> schur(CG);
//   // ZeroGuesser<typename Action::FermionField> ZG;

//   CG<typename Action::FermionField> cg(1.0e-10, 1000);
//   propagator = Zero();
// }

// Solver action
template <class Action>
void SolveWilson(Action &D, LatticePropagator &source,
                 LatticePropagator &propagator) {
  GridBase *UGrid =
      D.GaugeGrid(); // Wilson is 4D, so GaugeGrid and FermionGrid are the same 
    

  // We only need 4D Lattice Fermions
  typename Action::FermionField src(UGrid);
  typename Action::FermionField result(UGrid);

  // Wilson solver setup
  ConjugateGradient<typename Action::FermionField> CG(1.0e-12, 10000);
  SchurRedBlackDiagTwoSolve<typename Action::FermionField> schur(CG);
  ZeroGuesser<typename Action::FermionField> ZG;

  propagator = Zero();

  for (int s = 0; s < Ns; s++) {
    for (int c = 0; c < Nc; c++) {
      // Use the Action template to tell Grid how to map the memory
      PropToFerm<Action>(src, source, s, c);

      result = Zero();

      // Solver call: Wilson actions work directly on 4D fields
      schur(D, src, result, ZG);

      std::cout << GridLogMessage << "Spin " << s << " Color " << c << "Solved"<< std::endl;
      
                

      // Map the 4D result back into the Propagator
      FermToProp<Action>(propagator, result, s, c);
    }
  }
}

class MesonFile : Serializable {
public:
  GRID_SERIALIZABLE_CLASS_MEMBERS(MesonFile, std::vector<std::vector<Complex>>,
                                  data);
};

void MesonTrace(std::string file, LatticePropagator &q) {
  Gamma G5(Gamma::Algebra::Gamma5);
  LatticeComplex pion_CF(q.Grid());
  MesonFile PF;

  pion_CF = trace(G5 * q * G5 * adj(q));

  std::vector<TComplex> pion_T;
  sliceSum(pion_CF, pion_T, Tdir);

  int nt = pion_T.size();
  std::vector<Complex> corr(nt);

  for (int t = 0; t < nt; t++) {
    corr[t] = TensorRemove(pion_T[t]);
    std::cout << "t " << t << " " << corr[t] << std::endl;
  }

  PF.data.push_back(corr);
  XmlWriter WR(file);
  write(WR, "PionFile", PF);
}

int main(int argc, char **argv) {

  Grid_init(&argc, &argv);

  // Double precision grids
  GridCartesian *UGrid = SpaceTimeGrid::makeFourDimGrid(
      GridDefaultLatt(), GridDefaultSimd(Nd, vComplex::Nsimd()),
      GridDefaultMpi());

  GridRedBlackCartesian *UrbGrid =
      SpaceTimeGrid::makeFourDimRedBlackGrid(UGrid);

  // Write gauge configuration all over the grid
  LatticeGaugeField Umu(UGrid);

  // load gauge configurations in nersc format or direct generate
  std::string config;
  if (argc > 1 &&
      argv[1][0] !=
          '-') { /*If user gave a command-line argument AND it is not an option
                    flag → treat it as a configuration filename.*/
    std::cout << GridLogMessage << "Loading configuration from" << argv[1]
              << std::endl;
    FieldMetaData header;
    NerscIO::readConfiguration(Umu, header, argv[1]);
    config = argv[1];
  } else {
    std::cout << GridLogMessage << "Uisng hot configuration" << std::endl;
    SU<Nc>::ColdConfiguration(Umu);
    config = "ColdConfig";
  }
  std::cout << GridLogMessage
            << "Plaquette = " << WilsonLoops<GimplR>::avgPlaquette(Umu)
            << std::endl;

  RealD mass_l = -0.7426;
  std::vector<Complex> boundary = {1, 1, 1, -1};
 

  typedef WilsonFermionD FermionAction;
  FermionAction::ImplParams Params(boundary);

  FermionAction Dw(Umu, *UGrid, *UrbGrid, mass_l, Params);

  Coordinate src_site({0, 0, 0, 0});
  LatticePropagator source(UGrid);
  // PointSource(src_site, source);
  GaussianSource(src_site, Umu, source);

  // Propagator
  LatticePropagator prop(UGrid);

  // solve
  SolveWilson(Dw, source, prop);

  // pion_Corr
  MesonTrace("pion.xml", prop);

  Grid_finalize();
}
