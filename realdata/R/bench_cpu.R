# Time per gene of spdeST.estimate() and time per pair of the PCA-learning test
# on synthetic data, for one installed library: Rscript bench_cpu.R <library>
a<-commandArgs(TRUE); .libPaths(c(a[1],.libPaths())); library(Matrix); library(spdeST); set.seed(5)
d<-c(12,12,13); n<-20000L; m<-prod(d)
D<-function(k){L<-bandSparse(k,k,c(-1,0,1),list(rep(-1,k-1),rep(2,k),rep(-1,k-1))); L[1,1]<-L[k,k]<-1; L}; I<-function(k)Diagonal(k)
K<-kronecker(I(d[3]),kronecker(I(d[2]),D(d[1])))+kronecker(I(d[3]),kronecker(D(d[2]),I(d[1])))+kronecker(D(d[3]),kronecker(I(d[2]),I(d[1])))+.3*Diagonal(m)
Q<-as(as(crossprod(K),"generalMatrix"),"CsparseMatrix"); x<-sapply(d,function(k)runif(n,1,k)); f<-floor(x); w<-x-f; A<-0
for(h in 0:7){b<-c(h%%2,(h%/%2)%%2,h%/%4); A<-A+sparseMatrix(1:n,f[,1]+b[1]+d[1]*(f[,2]+b[2]-1)+d[1]*d[2]*(f[,3]+b[3]-1),x=apply(sapply(1:3,function(j)if(b[j])w[,j] else 1-w[,j]),1,prod),dims=c(n,m))}
A<-as(A,"CsparseMatrix"); ct<-factor(sample(15,n,TRUE)); X<-model.matrix(~ct); g<-colSums(A)
u<-backsolve(chol(as.matrix(Q)),matrix(rnorm(2*m),m)); v<-as.matrix(A%*%u); v<-sweep(v,2,apply(v,2,sd),"/")*.5
Y<-t(sapply(1:2,function(j)rnbinom(n,mu=exp(v[,j]+log(c(1,.3)[j])+rnorm(15,0,.4)[ct]),size=2))); storage.mode(Y)<-"double"
t0<-proc.time()[3]; e<-spdeST:::spde.estimate(Y,X,A,Q,constraint=g,threads=1L,feature_id=c("a","b")); s1<-(proc.time()[3]-t0)/2
k<-80L; N<-120L; r<-100L; q<-300L; ev<-exp(-seq(0,8,length.out=q)); R<-matrix(0,k*k,N); C<-matrix(0,N,r)
for(i in 1:N){M<-crossprod(qr.Q(qr(diag(k)+matrix(rnorm(k*k),k)*.05))%*%diag(sqrt(ev[1:k]*exp(rnorm(k,0,.3))))); R[,i]<-chol((M+t(M))/2+diag(1e-12,k)); C[i,]<-c(sqrt(sum(M^2)),rnorm(r-1,0,.02))}
B<-matrix(rnorm(q*N,0,.3),q,N); t2<-system.time(o<-spdeST:::mgcvst_pca_spa_block_cpp(B,C,matrix(C[,1]^2,1),matrix(.5,1,1),R,rep(1,N),1L,N-1L,threads=1L))[3]
cat("RESULT",as.character(packageVersion("spdeST")),spdeST:::mgcvst_simd_cpp(),"| estimate s/gene",round(s1,3),"| us/pair",round(t2/nrow(o)*1e6,1),"| tau",format(e$tau,digits=10),"| size",format(e$size,digits=10),"| sum",format(colSums(o)[1:min(6,ncol(o))],digits=10),"\n")
