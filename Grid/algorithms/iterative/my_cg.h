// #pragma once

// NAMESPACE_BEGIN(Grid);
// template <class Field> class my_CG : public OperatorFunction<Field> {
// public:
//   using OperatorFunction<Field>::operator();

//   RealD tol;
//   int maxiter;

//   my_CG(RealD tolerance, int maxiteration)
//       : tol(tolerance), maxiter(maxiteration) {}

//   // 🔵 ADD THIS FUNCTION
//   template <class Action>
//   void SolveNormal(Action &D, const Field &src, Field &psi) {
//     // Build A = D†D
//     MdagMLinearOperator<Action, Field> A(D);

//     // Build RHS = D† src
//     Field rhs(src.Grid());
//     D.Mdag(src, rhs);

//     // Call your CG operator()
//     (*this)(A, rhs, psi);
//   }

//   // 🔵 Your existing CG implementation
//   void operator()(LinearOperatorBase<Field> &Linop, const Field &src,
//                   Field &psi) {
//     RealD ssq;
//     RealD rr, rrplus, pAp, pAAp;
//     RealD alpha, beta;

//     GridBase *grid = src.Grid();

//     psi.Checkerboard() = src.Checkerboard();
//     conformable(psi, src);

//     Field r(grid), p(grid), Ap(grid);

//     ssq = norm2(src);
//     if (ssq == 0) {
//       psi = Zero();
//       return;
//     }

//     RealD guess = norm2(psi);

//     if (guess == 0.0) {
//       r = src;
//       p = r;
//     } else {
//       Linop.HermOp(psi, Ap);
//       axpy(r, -1.0, Ap, src);
//       p = r;
//     }

//     rr = norm2(r);

//     if (rr / ssq <= tol * tol) {
//       std::cout << GridLogMessage << "Initial guess is converged\n";
//       return;
//     }
//     typedef typename Field::vector_object::scalar_object scalar_type;
//     for (int k = 0; k < maxiter; k++) {
//       Linop.HermOpAndNorm(p, Ap, pAp, pAAp);
//       // pAp = real(innerProduct(p, Ap));

//       alpha = rr / pAp;
//       // axpy(psi, alpha, p, psi);
//       axpy(r, -alpha, Ap, r);

//       rrplus = norm2(r);

//       if (rrplus / ssq <= tol * tol) {
//         std::cout << GridLogMessage << "CG converged on iteration :" << k + 1
//                   << std::endl;
//         return;
//       }

//       beta = rrplus / rr;
//       // axpy(p, beta, p, r);

//       // autoView(psi_v, psi, AcceleratorWrite);
//       // autoView(p_v, p, AcceleratorWrite);
//       // autoView(r_v, r, AcceleratorRead);

//       // accelerator_for(ss, p_v.size(), Field::vector_object::Nsimd(), {
//       //   // Update Solution: psi = alpha*p + psi
//       // coalescedWrite(psi_v[ss], alpha* p_v(ss) + psi_v[ss]);

//       //   // Update Search Direction: p = beta*p + r
//       // coalescedWrite(p_v[ss], beta * p_v(ss) + r_v(ss));
//       // });
//       auto r_v = r.View();
//       auto psi_v = psi.View();
//       auto p_v = p.View();
//       autp Ap_v = Ap.View();
//       accelerator_loop(s, p_v, {
//         psi_v[s] = psi_v[s] + a * p_v[s];
//         p_v[s] = p_v[s] * b + r_v[s];
//       });

//       rr = rrplus;
//     }

//     std::cout << GridLogMessage << "CG did not converge after " << maxiter
//               << " iterations\n";
//   }
// };
// NAMESPACE_END(Grid);





#pragma once

NAMESPACE_BEGIN(Grid);

template <class Field> class my_CG : public OperatorFunction<Field> {
public:
  using OperatorFunction<Field>::operator();

  RealD tol;
  int maxiter;

  my_CG(RealD tolerance, int maxiteration)
      : tol(tolerance), maxiter(maxiteration) {}

  // 🔵 SolveNormal function
  template <class Action>
  void SolveNormal(Action &D, const Field &src, Field &psi) {
    // Build A = D†D
    MdagMLinearOperator<Action, Field> A(D);

    // Build RHS = D† src
    Field rhs(src.Grid());
    D.Mdag(src, rhs);

    // Call your CG operator()
    (*this)(A, rhs, psi);
  }

  // 🔵 Your CG implementation - CORRECTED to match official Grid style
  void operator()(LinearOperatorBase<Field> &Linop, const Field &src,
                  Field &psi) {
    
    GridBase *grid = src.Grid();
    
    psi.Checkerboard() = src.Checkerboard();
    conformable(psi, src);

    // CG variables
    RealD cp, c, a, d, b, ssq;
    
    // Allocate work fields
    Field p(grid), Ap(grid), r(grid);

    // Compute source norm
    ssq = norm2(src);
    if (ssq == 0.0) {
      psi = Zero();
      std::cout << GridLogMessage << "my_CG: source is zero\n";
      return;
    }

    // Initial residual
    RealD guess = norm2(psi);
    if (guess == 0.0) {
      r = src;
      p = r;
      a = ssq;
    } else {
      Linop.HermOp(psi, Ap);
      r = src - Ap;
      p = r;
      a = norm2(p);
    }
    cp = a;

    // Stopping criterion
    RealD rsq = tol * tol * ssq;

    // Check if already converged
    if (cp <= rsq) {
      std::cout << GridLogMessage << "my_CG: initial guess already converged\n";
      return;
    }

    std::cout << GridLogIterative << "my_CG: starting, |src|²=" << ssq 
              << ", target=" << tol << std::endl;

    // ========== MAIN CG LOOP ==========
    for (int k = 1; k <= maxiter; k++) {
      
      c = cp;  // Save old residual norm

      // Matrix-vector product: Ap = A·p
      Linop.HermOp(p, Ap);

      // α = (r,r) / (p,Ap)
      ComplexD dc = innerProduct(p, Ap);
      d = dc.real();
      a = c / d;

      // ✅ FUSED OPERATION: r = r - α*Ap  AND  cp = |r|²
      cp = axpy_norm(r, -a, Ap, r);
      
      // β = |r_new|² / |r_old|²
      b = cp / c;

      // ✅ UPDATE psi and p using Grid's official accelerator pattern
      {
        autoView(psi_v, psi, AcceleratorWrite);
        autoView(p_v, p, AcceleratorWrite);
        autoView(r_v, r, AcceleratorWrite);
        
        accelerator_for(ss, p_v.size(), Field::vector_object::Nsimd(), {
          // psi = psi + α*p
          coalescedWrite(psi_v[ss], a * p_v(ss) + psi_v(ss));
          // p = r + β*p
          coalescedWrite(p_v[ss], b * p_v(ss) + r_v(ss));
        });
      }

      // Logging
      if ((k % 100) == 0) {
        std::cout << GridLogMessage << "my_CG: iteration " << k
                  << " residual " << std::sqrt(cp / ssq) 
                  << " target " << tol << std::endl;
      }

      // ========== CONVERGENCE CHECK ==========
      if (cp <= rsq) {
        // Compute true residual
        Linop.HermOp(psi, Ap);
        Field diff = src - Ap;
        RealD true_residual = std::sqrt(norm2(diff) / ssq);
        
        std::cout << GridLogMessage << "my_CG: converged at iteration " << k
                  << "\n\tComputed residual: " << std::sqrt(cp / ssq)
                  << "\n\tTrue residual: " << true_residual
                  << "\n\tTarget: " << tol << std::endl;
        return;
      }
    }

    // Did not converge
    std::cout << GridLogMessage << "my_CG: did NOT converge after " 
              << maxiter << " iterations. Residual = " 
              << std::sqrt(cp / ssq) << std::endl;
  }
};

NAMESPACE_END(Grid);