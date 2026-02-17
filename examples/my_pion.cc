#include <Grid/Grid.h>
#include <string>
using namespace std;
using namespace Grid;

// typedef PeriodicGimplR GimplR;
// void PointSource(Coordinate &coor, LatticePropagator &source) {
//   //  Coordinate coor({0,0,0,0});
//   source = Zero();
//   SpinColourMatrix kronecker;
//   kronecker = 1.0;
//   pokeSite(kronecker, source, coor);
// }

// template <class Action>
// void SolveAction(Action &D, LatticePropagator &source,
//                  LatticePropagator &propagator) {
//   Grid::GridBase *UGrid = D.GaugeGrid();

//   typename Action::FermionField src(UGrid);
//   typename Action::FermionField result(UGrid);
//   LinearOperatorBase::MdagMLinearOperator<Action, FermionField> HermOp(D);
//   CG<Action::FermionField> cg(1.0e-10, 1000);
//   propagator = Zero();
//   for (int s = 0; s < Ns; s++) {
//     for (int c = 0; c < Nc; c++) {
//       PropToFerm<Action>(src, source, s, c);
//       result = Zero();
//       // CG for non-hermitian actions (like Wilson)
//       // usually solves MdagM * result = Mdag * src.
//       // We must apply Mdag to the source first!
//       Action::FermionField Mdag_src(UGrid);
//       D.Mdag(src, Mdag_src);
//       // solve the action(here we don't care about which action)
//       cg(HermOp, Mdag_src, result);
//       FermToProp<Action>(propagator, result, s, c);
//     }
//   }
// }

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
  SpinColourMatrix kroncker;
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

template <class Action>
void SolveAction(Action &D, LatticePropagator &source,
                 LatticePropagator &propagator) {
  Grid::GridBase *UGrid = D.GaugeGrid();

  // Use typedef to keep the code readable
  typedef typename Action::FermionField FermionField;

  FermionField src(UGrid);
  FermionField result(UGrid);
  FermionField Mdag_src(UGrid);

  // Create the operator wrapper
  // MdagMLineaOperator<Action, FermionField> HermOp(D);
  NonHermitianLinearOperator<Action, FermionField> Op(D);

  //  Setup the solver
  // CG<FermionField> cg(1.0e-10, 1000);
  BiCGSTAB<FermionField> bicgstab(1.0e-5, 100000,false);

  propagator = Zero();

  for (int s = 0; s < Ns; s++) {
    for (int c = 0; c < Nc; c++) {
      PropToFerm<Action>(src, source, s, c);
      result = Zero();

      // //  Prepare the RHS: Mdag * src
      // D.Mdag(src, Mdag_src);

      // // CALL the solver with the OPERATOR, not the Action
      // cg(HermOp, Mdag_src, result);
      bicgstab(Op,src,result);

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

  // std::vector<TComplex> pion_T;
  // sliceSum(pion_CF, pion_T, Tdir);

  //z direction
    std::vector<TComplex> pion_Z;
  sliceSum(pion_CF, pion_Z, Zdir);

  int nz = pion_Z.size();
  std::vector<Complex> corr(nz);

  for (int z = 0; z < nz; z++) {
    corr[z] = TensorRemove(pion_Z[z]);
    std::cout << "z " << z << " " << corr[z] << std::endl;
  }

  PF.data.push_back(corr);
  XmlWriter WR(file);
  write(WR, "PionFile", PF);
}

int main(int argc, char **argv) {

  Grid_init(&argc, &argv);

  GridCartesian *grid = SpaceTimeGrid::makeFourDimGrid(
      GridDefaultLatt(), GridDefaultSimd(Nd, vComplex::Nsimd()),
      GridDefaultMpi());

  GridRedBlackCartesian *UrbGrid = SpaceTimeGrid::makeFourDimRedBlackGrid(grid);

  Grid::LatticeGaugeField Umu(grid);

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
    std::cout << GridLogMessage << "Uisng cold configuration" << std::endl;
    SU<Nc>::ColdConfiguration(Umu);
    config = "ColdConfig";
  }

  std::cout << GridLogMessage
            << "Plaquette = " << WilsonLoops<GimplR>::avgPlaquette(Umu)
            << std::endl;

  // Wilson Clover action
  RealD mass = -0.75;
  std::vector<Grid::Complex> boundary = {1, 1, 1, 1};

  typedef Grid::WilsonCloverFermionD FermionAction;
  FermionAction::ImplParams Params(boundary);
  FermionAction W(Umu, *grid, *UrbGrid, mass,1.0, 1.0,WilsonAnisotropyCoefficients(), Params);

  // define where does source define
  Grid::Coordinate src_site({0, 0, 0, 0});
  // define source as a propagator
  LatticePropagator source(grid);
  // implement kroncker(point) source
  GaussianSource(src_site, Umu,source);

  // define Lattice Propagator
  LatticePropagator prop(grid);

  SolveAction(W, source, prop);
  MesonTrace("pion.xml", prop);
  Grid::Grid_finalize();
}
