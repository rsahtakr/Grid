// // #include<iostream>
// // int main(){
// //     std::cout<<"Hello World"<<std::endl;
// //     return 0;
// // }

// #include "qcd/QCD.h"
// #include <Grid/Grid.h>
// using namespace Grid;

// template <class Gimpl, class Field>
// class CovariantLaplacianCShift : public SparseMatrixBase<Field> {
// public:
//   INHERIT_GIMPL_TYPES(Gimpl);

//   GridBase *grid;
//   GaugeField U;
//   RealD m2 = 1.0e-2;
//   CovariantLaplacianCShift(GaugeField &_U) : grid(_U.grid()), U(_U) {};
//   virtual GridBase *Grid(void) { return grid; };

//   virtual void M(const Field &in, Field &out) {
//     out = Zero();
//     for (int mu = 0; mu < Nd - 1; mu++) {
//       GaugeLinkField Umu = PeekIndex<LorentzIndex>(U, mu); // NB: Inefficent
//       out = out - Gimpl::CovShiftForward(Umu, mu, in);
//       out = out - Gimpl::CovShiftBackward(Umu, mu, in);
//       out = out + 2.0 * in + m2 * in;
//     }
//   };
//   virtual void Mdag(const Field &in, Field &out) {
//     M(in, out);
//   }; // Laplacian is hermitian
//   virtual void Mdiag(const Field &in, Field &out) {
//     assert(0);
//   }; // Unimplemented need only for multigrid
//   virtual void Mdir(const Field &in, Field &out, int dir, int disp) {
//     assert(0);
//   }; // Unimplemented need only for multigrid
//   virtual void MdirAll(const Field &in, std::vector<Field> &out) {
//     assert(0);
//   }; // Unimplemented need only for multigrid
// };

// int main(int argc, char **argv) {
//   Grid_init(&argc, &argv);
//   typedef LatticeColourVector Field;
//   auto latt_size = GridDefaultLatt();
//   auto simd_layout = GridDefaultSimd(Nd, vComplex::Nsimd());
//   auto mpi_layout = GridDefaultMpi();

//   GridCartesian Grid(latt_size, simd_layout, mpi_layout);
//   GridParallelRNG RNG(&Grid);
//   RNG.SeedFixedIntegers(std::vector<int>({45, 12, 81, 9}));

//   LatticeGaugeField U(&Grid);
//   SU<Nc>::ColdConfiguration(RNG, U);
//   typedef CovariantLaplacianCShift<PeriodicGimplR, Field> laplacian_t;
//   laplacian_t Laplacian(U);

//   Coordinate site({0, 0, 0, 0});
//   Field kronecker(&Grid);
//   pokeSite(LatticeColourVector, kronecker, site);


//   Field psi(&Grid);
//   Field r(&Grid);
//   psi = Zero();
//   HermitianLinearOperator<laplacian_t, Field> HermOp(Laplacian);
//   CG<LatticeColourVector> cg(1.0e-10, 1000);
//   cg(HermOp, kronecker, psi);

//   Field R(&Grid);
//   Laplacian.M(psi, r);
//   r = kronecker - r;
//   std::cout << "True residual" << norm2(r) << std::endl;
//   Grid_finalize();
// }
// #include <iostream>
// int main(){
//   std::cout<<"Hi sudipta!"<<std::endl;
//   return 0;
// }
#include <Grid/Grid.h>
using namespace Grid;

template<class Gimpl, class Field>
class CovariantLaplacianCShift : public SparseMatrixBase<Field>
{
public:
    INHERIT_GIMPL_TYPES(Gimpl);

    GridBase* grid;
    GaugeField U;          // FIXED: GaugeField not GAugeField
    RealD m2 = 1.0e-2;
    
    CovariantLaplacianCShift(GaugeField& _U) : grid(_U.Grid()), U(_U) {};  // FIXED: Grid() not grid()
    
    virtual GridBase* Grid(void) { return grid; };

    virtual void M(const Field &in, Field &out)
    {
        out = Zero();
        
        for (int mu = 0; mu < Nd - 1; mu++) {
            GaugeLinkField Umu = PeekIndex<LorentzIndex>(U, mu);
            out = out - Gimpl::CovShiftForward(Umu, mu, in);    
            out = out - Gimpl::CovShiftBackward(Umu, mu, in);
            out = out + 2.0 * in;  // FIXED: +2 for each direction (diagonal term)
        }
        
        // FIXED: Add mass term ONCE, outside the loop
        out = out + m2 * in;
    };
    
    virtual void Mdag(const Field &in, Field &out) { M(in, out); };  // Laplacian is Hermitian
    virtual void Mdiag(const Field &in, Field &out) { assert(0); };
    virtual void Mdir(const Field &in, Field &out, int dir, int disp) { assert(0); };
    virtual void MdirAll(const Field &in, std::vector<Field> &out) { assert(0); };
};


int main(int argc, char** argv) {  // FIXED: Added argc, argv
    
    Grid_init(&argc, &argv);
    
    typedef LatticeColourVector Field;
    
    auto latt_size   = GridDefaultLatt();
    auto simd_layout = GridDefaultSimd(Nd, vComplex::Nsimd());  // FIXED: vComplex not vVomplex
    auto mpi_layout  = GridDefaultMpi();

    GridCartesian Grid(latt_size, simd_layout, mpi_layout);
    GridParallelRNG RNG(&Grid);
    RNG.SeedFixedIntegers(std::vector<int>({45, 12, 81, 9}));

    LatticeGaugeField U(&Grid);  // FIXED: LatticeGaugeField not LAtticeGaugeField
    SU<Nc>::ColdConfiguration(RNG, U);
    
    typedef CovariantLaplacianCShift<PeriodicGimplR, Field> laplacian_t;
    laplacian_t Laplacian(U);

    // FIXED: Create and initialize the Kronecker delta source
    Coordinate site({0, 0, 0, 0});
    Field kronecker(&Grid);
    kronecker = Zero();
    
    ColourVector ColourKronecker;  // FIXED: Declare the variable
    ColourKronecker = Zero();
    ColourKronecker()()(0) = 1.0;  // Set color index 0 to 1
    pokeSite(ColourKronecker, kronecker, site);

    // Solve using CG
    Field psi(&Grid);
    psi = Zero();
    
    // HermitianLinearOperator<laplacian_t, Field> HermOp(Laplacian);
    // CG<Field> cg(1.0e-10, 1000);
    // cg(HermOp, kronecker, psi);
    NonHermitianLinearOperator<laplacian_t, Field> Op(Laplacian);
    BiCGSTAB<Field> bicgstab(1.0e-5, 100000,false);
    bicgstab(Op,kronecker,psi);

    // Verify solution
    Field r(&Grid);  // FIXED: Consistent variable name 'r'
    Laplacian.M(psi, r);
    r = kronecker - r;
    
    std::cout << "True residual: " << norm2(r) << std::endl;
    
    Grid_finalize();
    return 0;
}