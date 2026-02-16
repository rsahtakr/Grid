#pragma once

NAMESPACE_BEGIN(Grid);

template<class Field> 
class CG : public OperatorFunction<Field>{
    public :
       using OperatorFunction<Field>::operator();//here it is an object but behalve like a function

       RealD tol;
       int maxiter;

       CG(RealD tolerance,int maxiteration): tol(tolerance), maxiter(maxiteration){}; //constructor

       void operator()(LinearOperatorBase<Field> & Linop,const Field & src, Field& psi){ /*operator(): Makes the class callable 
        as CG(Linop, src, psi)*/ //where Linop: The linear operator A (implements HermOp , Op, HermOpAndNorm,..etc)
 

        RealD ssq; //ssq=<src,src>
        RealD rr,rrplus,pAp;//rr=<r,r>; rrplus=< r_+1 , r_+1 > ; pAp=<p,Ap>
        RealD alpha,beta;//alpha=(rr)/pAp ; beta=(rrplus)/(rr)

        GridBase *grid=src.Grid();

        psi.Checkerboard() = src.Checkerboard();

        conformable(psi, src);
        //Fields needed for CG
        Field r(grid),p(grid),Ap(grid);

        ssq=norm2(src);
        if(ssq==0){
          psi=Zero();
          return;
        }

        RealD guess = norm2(psi);
      //initialization 
       if(guess==0.0){
          r=src;
          p=r;
        }

      //r=b - A * x
        else{
          Linop.HermOp(psi,Ap);
          axpy(r,-1.0,Ap,src);
          p=r;
        }

        rr=norm2(r);


       if (rr / ssq <= tol * tol) {
          std::cout << GridLogMessage << "Initial guess is converged \t" << std::endl;
          return;
        }
        
        for(int k=0;k<maxiter;k++){
            Linop.HermOp(p,Ap);
            pAp=real(innerProduct(p,Ap));
            alpha=rr/pAp;
            axpy(psi,alpha,p,psi);//1st -> output; 2nd->a(alpha); 3rd-> p ; 4th -> psi ::: 1st(output)=2nd(a)*3rd(p)+4th(input) ::[x=a*p+x]
            axpy(r,-alpha,Ap,r);
            
            // rrplus=axpy_norm2(r,-alpha,Ap,r);
            rrplus=norm2(r);
            
            
            if(rrplus/ssq <=tol*tol){
                std::cout<<GridLogMessage<<"Cg converged on iteration :"<<k +1 <<std::endl;
                return;
            }
            
            beta=rrplus/rr;
            axpy(p,beta,p,r);
            rr=rrplus;
            
        }
        std::cout << GridLogMessage<< "CG did not not converge after "<< maxiter << " iterations"<<std::endl;
              
              
       }
};
NAMESPACE_END(Grid);
