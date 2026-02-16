
// #include "lattice/Lattice_coordinate.h"
// #include "qcd/QCD.h"
#include <Grid/Grid.h>
// #include <Grid/qcd/action/fermion/WilsonFermion.h> // For WilsonImplD

#include <Grid/qcd/utils/BaryonUtils.h>
#include <iostream>

using namespace std;
using namespace Grid;

typedef SpinColourMatrix Propagator;
typedef SpinColourVector Fermion;
typedef PeriodicGimplR GimplR;


//Laplacian Operator defination and implementation 
template<class Gimpl, class Field> class CovariantLaplacianCshift : public SparseMatrixBase< Field>{

  public:
    INHERIT_GIMPL_TYPES(Gimpl);
    GridBase *grid;
    GaugeField U;
   

    CovariantLaplacianCshift(GaugeField &_U):  grid(_U.Grid()), U(_U) {};
    virtual GridBase *Grid(void) {return grid;}
    virtual void M (const Field &in, Field &out){
      out =Zero();
      for(int mu=0;mu<Nd-1;mu++){
        GaugeLinkField Umu=PeekIndex<LorentzIndex>(U,mu);
        out=out-Gimpl::CovShiftForward(Umu,mu,in);
        out=out-Gimpl::CovShiftBackward(Umu,mu,in);
        out=out+2.0*in;
      }
    };

     virtual void  Mdag (const Field &in, Field &out) { M(in,out);}; // Laplacian is hermitian
  virtual  void Mdiag    (const Field &in, Field &out)                  {assert(0);}; // Unimplemented need only for multigrid
  virtual  void Mdir     (const Field &in, Field &out,int dir, int disp){assert(0);}; // Unimplemented need only for multigrid
  virtual  void MdirAll  (const Field &in, std::vector<Field> &out)     {assert(0);}; // Unimplemented need only for multigrid

};
// Use popint source
void PointSource(Coordinate &coor, LatticePropagator &source) {

  // Coordinate coor{0,0,0,0};

  source = Zero();
  Propagator kroncker;
  kroncker = 1.0;
  pokeSite(kroncker, source, coor);
  std::cout<<"PointSource at "<<coor<<" "<<norm2(source)<<std::endl;
}


//Write Gaussian Smearing
template<class Field>
void GaussianSmear(LatticeGaugeField &U, Field &unsmeared, Field &smeared){
  typedef CovariantLaplacianCshift< GimplR, Field> Laplacian_t;
  Laplacian_t Laplacian(U);
  Integer Iterations=40;
  Real width=2.0;
  Real coeff=(width*width)/Real(4*Iterations);
  LatticeRealD rho(U.Grid());

  Field tmp(U.Grid());
  smeared=unsmeared;

  for(int n=0; n<Iterations;n++){
    Laplacian.M(smeared,tmp);
    smeared=smeared-coeff*tmp;
    std::cout<<"smear iter"<<n<<"\t"<<norm2(smeared)<<std::endl;
  }

}
void GaussianSource(Coordinate &site, LatticeGaugeField &U, LatticePropagator & source){
  LatticePropagator tmp(source.Grid());
  PointSource(site, source);
  std::cout<<"GaussianSource Kronecker"<<norm2(source)<<std::endl;
  tmp=source;
  GaussianSmear(U,  tmp, source);
  std::cout<<"GaussianSource Smeared"<<norm2(source)<<std::endl;

}
template <class Action>
void SolveWilson(Action &D, LatticePropagator &source,
                 LatticePropagator &propagator) {
  GridBase *UGrid =
      D.GaugeGrid(); 

  //Lattice Fermions
  typename Action::FermionField src(UGrid);
  typename Action::FermionField result(UGrid);

  // Wilson cg schur solver 
  ConjugateGradient<typename Action::FermionField> CG(1.0e-12, 10000);
  SchurRedBlackDiagTwoSolve<typename Action::FermionField> schur(CG);
  ZeroGuesser<typename Action::FermionField> ZG;

  propagator = Zero();

  for (int s = 0; s < Ns; s++) {
    for (int c = 0; c < Nc; c++) {
    
      PropToFerm<Action>(src, source, s, c);

      result = Zero();

      // Solver call
      schur(D, src, result, ZG);

      std::cout << GridLogMessage << "Spin " << s << " Color " << c << " Solved"
                << std::endl;

      // result back into the Propagator
      FermToProp<Action>(propagator, result, s, c);
    }
  }
}
class BaryonFile : Serializable {
public:
  GRID_SERIALIZABLE_CLASS_MEMBERS(BaryonFile, std::vector<std::vector<Complex>>,
                                  data);
};

void BaryonNucleon(LatticePropagator &Q1, LatticePropagator &Q2, std::string file) {
  GridBase *grid = Q1.Grid();
  LatticeComplex baryon_corr(grid);
  BaryonFile BF;

  // 1. Define Gamma matrices for the Nucleon (C * gamma5)
  Gamma G2(Gamma::Algebra::GammaY);
  Gamma G4(Gamma::Algebra::GammaT);
  Gamma G5(Gamma::Algebra::Gamma5);
  Gamma C = G2 * G4; // Charge Conjugation
  Gamma Cg5 = C * G5;

  // 2. Set contraction parameters
  int wick_contractions = 3; // In Grid, '3' often denotes the sum of both uud terms
  int parity = 1;            // Positive parity

  // 3. Call the function from the header you found
  // Note: ContractBaryons(q1, q2, q3, G_left_1, G_left_2, G_right_1, G_right_2, wick, parity, result)
  BaryonUtils<WilsonImplD>::ContractBaryons(Q1, Q1, Q2, Cg5, Cg5, Cg5, Cg5, 
                                            wick_contractions, parity, baryon_corr);

  // 4. Sum over time slices
  int t_dir = grid->Nd() - 1;
  std::vector<TComplex> baryon_T;
  sliceSum(baryon_corr, baryon_T, t_dir);

  // ... (Serialization code same as before)


  int nt = baryon_T.size();
  std::vector<Complex> corr(nt);
  for (int t = 0; t < nt; t++) {
    corr[t] = TensorRemove(baryon_T[t]);
    std::cout << "t " << t << " " << corr[t] << std::endl;
  }

  BF.data.push_back(corr);
  XmlWriter WR(file);
  write(WR, "BaryonFile", BF);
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

  //   // load gauge configurations in nersc format or direct generate
  //   std::string config;
  //   if (argc > 1 && argv[1][0] != '-') {
  //     std::cout << GridLogMessage << "Loading configuration from" << argv[1]
  //               << std::endl;
  //     FieldMetaData header;
  //     NerscIO::readConfiguration(Umu, header, argv[1]);
  //     config = argv[1];
  //   } else {
  //     std::cout << GridLogMessage << "Uisng hot configuration" << std::endl;
  //     SU<Nc>::ColdConfiguration(Umu);
  //     config = "ColdConfig";
  //   }
  // load gauge configuration (ILDG / LIME)
  // load gauge configuration (ILDG / LIME)
  // load gauge configuration (ILDG / LIME format)
  std::string config;
  if (argc > 1 && argv[1][0] != '-') {
    std::cout << GridLogMessage << "Loading ILDG/Lime configuration from "
              << argv[1] << std::endl;

    // Use the reader from the documentation you provided
    GridLimeReader Reader;
    Reader.open(argv[1]);

    // ILDG files store the gauge field in a record named "ildg-binary-data"
    Reader.readLimeLatticeBinaryObject(Umu, std::string("ildg-binary-data"));

    Reader.close();
    config = argv[1];
  } else {
    std::cout << GridLogMessage << "Using cold configuration" << std::endl;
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
   PointSource(src_site, source);
   //GaussianSource(src_site, Umu, source);
std::cout<<"PointSource at "<<std::endl;
  // Propagator
  LatticePropagator prop(UGrid);

  // solve
  SolveWilson(Dw, source, prop);

  BaryonNucleon(prop, prop, "baryon.xml");

  Grid_finalize();
}
