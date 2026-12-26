/* Copyright (C) 2005-2011 M. T. Homer Reid};
 *
 * This file is part of SCUFF-EM.
 *
 * SCUFF-EM is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * SCUFF-EM is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */

/*
 * libhmat.h   -- header file for libhmat
 *
 * homer reid  -- 3/2007 -- 11/2009
 */

#ifndef LIBHMAT_H
#define LIBHMAT_H

#include <stdio.h>
#include <stdarg.h>
#include <math.h>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>

/***************************************************************/
/***************************************************************/
/***************************************************************/
#ifndef cdouble
using cdouble = std::complex<double>;
#endif 
#ifndef ivec
using ivec = std::vector <int>;
#endif

/***************************************************************/
/***************************************************************/
/***************************************************************/
// values for the RealComplex argument to functions
#define LHM_REAL    0
#define LHM_COMPLEX 1

// values for the StorageType argument to functions
#define LHM_NORMAL    0    /* normal storage, no symmetry */
#define LHM_SYMMETRIC 1    /* non-hermitian symmetric, M_{ij} = M_{ji} */
#define LHM_HERMITIAN 2    /* hermitian symmetric, M_{ij} = M_{ji}^* */

// values for the FileType argument to functions
#define LHM_HDF5    0
#define LHM_TEXT    1
#define LHM_AUTO    -1 // infer from filename
int LHM_AUTO_FileType(const char *FileName);

// values for the How argument to Concat 
#define LHM_HORIZONTAL 0
#define LHM_VERTICAL 1

/***************************************************************/
/** A dense vector of real or complex entries, which may be
    created with specified dimensions, initialized from file, or
    exported to and imported from ASCII, HDF5, and MATLAB files.
 */
/***************************************************************/
class HVector
 { 
  public:  

   /** constructor entry points to create vectors of known length
       and data type (optionally with user-specified payload)
    */
   HVector(int N, int RealComplex = LHM_REAL, void *data = nullptr);
   HVector(int N, double *data);
   HVector(int N, cdouble *data);
   void InitHVector(int N, int RealComplex = LHM_REAL, void *data = nullptr);

   /** constructors that attempt to read vector in from a data file
    */
   HVector(const char *FileName, int FileType = LHM_AUTO, const char *Options = "");
   void ReadFromFile(const char *FileName, int FileType = LHM_AUTO, const char *Options = "");

   /** HDF5 file IO
    */
   void ImportFromHDF5(const char *FileName, const char *Name);
   void ExportToHDF5(const char *FileName, const char *format, ...);
   void ExportToHDF5(void *pHC, const char *format, ...);

   /** MATLAB file IO
    */
   void ExportToMATLAB(void *pCC, const char *format, ... );

   /** ASCII text file IO
    */
   void ImportFromText(const char *FileName, const char *Options = "");

   void ExportToText(const char *FileName, const char *Options = "");

   /** copy constructor
       deep copy; copy assignment deleted (C.21)
    */
   HVector(const HVector &V);
   HVector &operator=(const HVector &) = delete;

   /* destructor */
   ~HVector();

   /** get the value of an entry
    */
   cdouble GetEntry(int n) const;
   double GetEntryD(int n) const;

   /** copying another HVector of the same size
    */
   void Copy(const HVector *V);
   std::unique_ptr<HVector> Copy() { return std::make_unique<HVector>(*this); }

   /** set the value of an entry
    */
   void SetEntry(int n, double Entry);
   void SetEntry(int n, cdouble Entry);

   /** augment the value of an entry
    */
   void AddEntry(int n, double Entry);
   void AddEntry(int n, cdouble Entry);

   /** scale the entire vector by a scalar multiple
    */
   void Scale(double Alpha);
   void Scale(cdouble Alpha);

   cdouble Dot(HVector *B);   /* hermitian dot product    */
   cdouble DotU(HVector *B);  /* non-conjugated dot product */
   double  DotD(HVector *B);  /* real part of Dot()       */

   void Zero();

 // private:
   int N;
   int RealComplex;

   // pointers to the actual data storage. only one of these is 
   // used in a given instance so if i wanted to save 8 bytes i 
   // could put them into a union
   double *DV;
   cdouble *ZV;

   // flag to indicate whether we "own" the DV/ZV data & should free it
   bool ownsV;

   // if this field is nonzero on return from one of the 
   // constructors, it means the constructor failed and  
   // ErrMsg explains why 
   char *ErrMsg;
 };

/***************************************************************/
/** a couple of non-class methods that return newly allocated
    HVectors
 */
/***************************************************************/
std::unique_ptr<HVector> LinSpace(double Min, double Max, int Num);
std::unique_ptr<HVector> LogSpace(double Min, double Max, int Num);
std::unique_ptr<HVector> Concat(const HVector *V1, const HVector *V2);
std::unique_ptr<HVector> GetOmegaList(const char *OmegaFile,
                      cdouble *OmegaVals,  int nOmegaVals,
                      const char *LambdaFile,
                      cdouble *LambdaVals, int nLambdaVals);

/***************************************************************/
class SMatrix; // forward declaration used by a couple of HMatrix routines

/***************************************************************/
/** A dense matrix of real or complex entries, stored in
    row-major or column-major order.  HMatrix objects are the
    currency of data exchange between the <span class=SC>scuff-em</span>
    libraries; they may be created with specified dimensions,
    initialized from file, or exported to and imported from ASCII,
    HDF5, and MATLAB files.
 */
/***************************************************************/
class HMatrix
 { 
  public:  

   /** constructors that initialize the matrix with known sizes and
       storage parameters
    */
   HMatrix(int NRows, int NCols, int RealComplex = LHM_REAL,
	   int StorageType = LHM_NORMAL, void *data = nullptr);
   HMatrix(int NRows, int NCols, int pRealComplex, void *data);
   HMatrix(int NRows, int NCols, cdouble *data);
   HMatrix(int NRows, int NCols, double *data);
   /** deep copy; the new matrix owns freshly allocated storage.
       (The former HMatrix(HMatrix *, bool takedatandownership) steal
       path was removed in 2026-10-27 -- it had no in-tree users; a
       non-owning wrapper around an existing buffer is available via
       the void *data constructor entry points above.)
    */
   HMatrix(const HMatrix &M);
   HMatrix &operator=(const HMatrix &) = delete;
   void InitHMatrix(int NRows, int NCols, int RealComplex = LHM_REAL,
		    int StorageType = LHM_NORMAL, void *data = nullptr);

   /** constructors that attempt to read matrix in from a data file
    */
   HMatrix(const char *FileName, int FileType = LHM_AUTO, const char *Options = "");
   void ReadFromFile(const char *FileName, int FileType = LHM_AUTO, const char *Options = "");

   /** constructor that converts an SMatrix to an HMatrix
    */
   HMatrix(SMatrix *S);

   /** HDF5 file IO
    */
   void ImportFromHDF5(const char *FileName, const char *MatrixName, bool Init=true);
   void ExportToHDF5(const char *FileName, const char *format, ...);
   void ExportToHDF5(void *pHC, const char *format, ...);

   /** MATLAB file IO
    */
   void ExportToMATLAB(void *pCC, const char *format, ...);

   /** ASCII text file IO
    */
   void ImportFromText(const char *FileName, const char *Options = "");
   void ExportToText(const char *FileName, const char *Options = "");

   /* destructor */
   ~HMatrix(); 
   /** get the value of an entry
    */
   cdouble GetEntry(size_t nr, size_t nc) const;
   double GetEntryD(size_t nr, size_t nc) const;

   /** routines for setting, augmenting, scaling matrix entries
    */
   void SetEntry(size_t nr, size_t nc, double Entry);
   void SetEntry(size_t nr, size_t nc, cdouble Entry);

   void AddEntry(size_t nr, size_t nc, double Entry);
   void AddEntry(size_t nr, size_t nc, cdouble Entry);

   void ScaleEntry(size_t nr, size_t nc, cdouble ScaleFactor);

   void *GetColumnPointer(size_t nc);
   const void *GetColumnPointer(size_t nc) const;

   /** matlab-style fetching or setting of swaths of a matrix
    */
   double *GetEntriesD(const char *RowString, int Col, double *Entries=nullptr) const;
   cdouble *GetEntries(const char *RowString, int Col, cdouble *Entries=nullptr) const;
   double *GetEntriesD(int Row, const char *ColString, double *Entries=nullptr) const;
   cdouble *GetEntries(int Row, const char *ColString, cdouble *Entries=nullptr) const;
   std::unique_ptr<HMatrix> ExtractEntries(const char *RowColString) const;
   /** placement worker for the GetEntries family: fills the caller's B
       (allocating it only when B==nullptr on entry, in which case the
       caller owns the returned pointer).  Prefer ExtractEntries().
    */
   HMatrix *DoGetEntries(int RowStart, int RowStop, int RowInc, int RowLen,
                         int ColStart, int ColStop, int ColInc, int ColLen,
                         HMatrix *B, int RowOffset, int ColOffset) const;

   void SetEntriesD(const char *RowString, int Col, 
                    double *Entries, double Entry=0.0);
   void SetEntries(const char *RowString, int Col, 
                   cdouble *Entries, cdouble Entry=0.0);
   void SetEntriesD(int Row, const char *ColString, 
                    double *Entries, double Entry=0.0);
   void SetEntries(int Row, const char *ColString, 
                   cdouble *Entries, cdouble Entry=0.0);
   void SetEntriesD(const char *RowString, int Col, double Entry)
    { SetEntriesD(RowString, Col, nullptr, Entry); }
   void SetEntries(const char *RowString, int Col, cdouble Entry)
    { SetEntries(RowString, Col, nullptr, Entry); }
   void SetEntriesD(int Row, const char *ColString, double Entry)
    { SetEntriesD(Row, ColString, nullptr, Entry); }
   void SetEntries(int Row, const char *ColString, cdouble Entry)
    { SetEntries(Row, ColString, nullptr, Entry); }
   void DoSetEntries(int RowStart, int RowStop, int RowInc, int RowLen,
                     int ColStart, int ColStop, int ColInc, int ColLen,
                     HMatrix *B, cdouble Entry=0.0);

   /** routine for copying another HMatrix of the same size
    */
   void Copy(const HMatrix *M);
   std::unique_ptr<HMatrix> Copy() { return std::make_unique<HMatrix>(*this); }

   /** get the trace
    */
   cdouble GetTrace() const;
   double GetTraceD() const;

   /** scale the entire matrix by a scalar multiple
    */
   void Scale(double Alpha);
   void Scale(cdouble Alpha);

   void Zero();
   void ZeroBlock(int RowOffset, int NumRows, int ColOffset, int NumCols);
   void Adjoint();   // conjugate transpose 
   void Transpose(); // non-conjugate transpose

   // routines for inserting a smaller HMatrix into a larger one
   void InsertBlock(HMatrix *B, int RowOffset, int ColOffset, double ScaleFactor=1.0);
   void InsertBlockAdjoint(HMatrix *B, int RowOffset, int ColOffset, double ScaleFactor=1.0);
   void InsertBlockTranspose(HMatrix *B, int RowOffset, int ColOffset, double ScaleFactor=1.0);
   // insert a subblock of B
   void InsertBlock(HMatrix *B, int RowOffset, int ColOffset,
                    int NRB, int NCB, int BRowOffset, int BColOffset, double ScaleFactor=1.0);

   // like InsertBlock, but addition rather than replacement
   void AddBlock(HMatrix *B, int RowOffset, int ColOffset, cdouble ScaleFactor=1.0);
   void AddBlockAdjoint(HMatrix *B, int RowOffset, int ColOffset, cdouble ScaleFactor=1.0);
   void AddBlock(SMatrix *B, int RowOffset, int ColOffset, cdouble ScaleFactor=1.0);
   void Add(HMatrix *B, cdouble ScaleFactor=1.0);
   void Add(SMatrix *B, cdouble ScaleFactor=1.0);

   // sort of the inverse of InsertBlock
   void ExtractBlock(int RowOffset, int ColOffset, HMatrix *B);

   /** sort the rows by the values of one or more columns
    */
   void Sort(std::vector<int> SortColumns,
             std::vector<char> SortType);
   void Sort(std::vector<int> SortColumns);
   void Sort(int SortColumn, const char *Options=nullptr);

   // compute vector-matrix-vector product X'*this*Y
   cdouble BilinearProduct(HVector *X, HVector *Y=nullptr);
   double BilinearProductD(HVector *X, HVector *Y=nullptr);

   /*--------------------------------------------------------------*/
   /*- the following routines are wrappers around LAPACK or BLAS   */
   /*- calls, possibly with some pre- or post-processing           */
   /*--------------------------------------------------------------*/
   // matrix-matrix multiply, this * B -> C (xgemm)
   // options example: "--transA T" or "--transA T --transB C"
   //  (to use non-hermitian transpose of A and hermitian adjoint of B)
   void Multiply(HMatrix *B, HMatrix *C, const char *Options=nullptr); 

   /** matrix-matrix multiply with only the diagonal elements
       of the product matrix computed (using ddot or zdotu)
    */
   void GetMatrixProductDiagonal(HMatrix *B, HVector *DAB);

   /** matrix-vector multiplication, this*X = Y (xgemv))
       Trans='C' or 'T' for hermitian / non-hermitian adjoint
    */
   void Apply(HVector *X, HVector *Y, char Trans=0);
   
   /** routines for LU-factorizing, solving, inverting
       (xgetrf, xgetrs, xgetri).  The factorized state -- the factorized
       matrix entries plus the pivot array -- survives HDF5 export/import:
       a matrix exported after LUFactorize() may be imported and passed
       directly to LUSolve()/LUInvert().
    */
   int LUFactorize();
   int LUSolve(HVector *X);
   int LUSolve(HMatrix *X);
   int LUSolve(HMatrix *X, int nrhs);
   int LUSolve(HMatrix *X, char Trans);
   int LUSolve(HMatrix *X, char Trans, int nrhs);
   int LUInvert();

   /** routines for cholesky-factorizing, solving, inverting
       (xpotrf, xpotrs, xpotri)
    */
   int CholFactorize();
   int CholSolve(HVector *X);
   int CholSolve(HMatrix *X);
   int CholSolve(HMatrix *X, int nrhs);

   /** routine for qr-factorizing (xgeqrf); Q and R are caller-owned
       buffers of the right sizes (Q is NRxNR, R is NRxNC)
    */
   int QR(HMatrix &Q, HMatrix &R);

   /** eigenvalues (and optionally eigenvectors) of symmetric/
       hermitian matrices (dsyevr / zheevr).  The allocating forms
       return a newly allocated vector of eigenvalues; the U buffer,
       if supplied, must have the matrix's dimensions and receives
       the eigenvectors.  The filling forms store into caller-owned
       buffers of the right sizes.
    */
   std::unique_ptr<HVector> Eig();
   std::unique_ptr<HVector> Eig(HMatrix &U);
   void Eig(HVector &Lambda);
   void Eig(HVector &Lambda, HMatrix &U);

   /** same, for non-symmetric matrices (dgeevx / zgeevx)
    */
   std::unique_ptr<HVector> NSEig();
   std::unique_ptr<HVector> NSEig(HMatrix &U);
   void NSEig(HVector &Lambda);
   void NSEig(HVector &Lambda, HMatrix &U);

   /** singular-value decomposition (xgesvd); the U/VT buffers, if
       supplied, may be either full-size (NRxNR / NCxNC) or compact
       (NRxNRCMin / NRCMinxNC)
    */
   std::unique_ptr<HVector> SVD();
   std::unique_ptr<HVector> SVD(HMatrix &U, HMatrix &VT);
   void SVD(HVector &Sigma);
   void SVD(HVector &Sigma, HMatrix &U, HMatrix &VT);

   /** matrix norm
    */
   double GetNorm(bool UseInfinityNorm=false);

   /** routine for estimating reciprocal of condition
       number (assumes LUFactorize() has been called)
    */
   double GetRCond(double ANorm, bool UseInfinityNorm=false);

   size_t inline NumEntries() 
    { return StorageType==LHM_NORMAL ? ((size_t)NR)*NC : ((size_t)NR)*(NR+1)/2; }

 // private:
   int NR, NC;
   int RealComplex;
   int StorageType;
   int *ipiv;

   // LAPACK info returned by the last LUFactorize() (0 = nonsingular).
   // LUSolve()/LUInvert() abort with this information instead of silently
   // returning NaN solutions when the factorization hit a zero pivot
   // (upstream issue #223: an open single-sided PEC plate gives a truly
   // singular BEM matrix; every application ignores LUFactorize()'s return
   // value, so the user only ever saw NaN).
   int LUInfo=0;

   // pointers to the actual data storage. only one of these is 
   // used in a given instance so if i wanted to save 8 bytes i 
   // could put them into a union
   double *DM;
   cdouble *ZM;

   // internally-stored workspaces that are automatically
   // allocated as necessary for various LAPACK routines.
   // work is a single byte scratch buffer; routines that take multiple
   // scratch pointers (e.g. complex LAPACK routines with separate
   // zwork/rwork arguments) carve non-owning typed views out of it
   // at computed offsets -- that intra-buffer layout is deliberate.
   // work.size() is the authoritative byte capacity; lwork mirrors
   // work.size()/sizeof(double) for legacy inspection.  iwork/liwork
   // are the integer workspace equivalents.
   std::vector<std::byte> work;
   int lwork;
   std::vector<int> iwork;
   int liwork;

   // flag to indicate whether we "own" the DM/ZM data & should free it
   bool ownsM; 
   // if this field is nonzero on return from one of the 
   // constructors, it means the constructor failed and  
   // ErrMsg explains why 
   char *ErrMsg;

   // static class methods for opening and closing HDF5 contexts
   static void *OpenHDF5Context(const char *format, ... );
   static void CloseHDF5Context(void *pHC);

   /** write a caller-defined string-valued metadata dataset into an
       open HDF5 context (e.g. to annotate a matrix file with provenance
       information), and read such a dataset back from a file.  Both
       return true on success and false on any failure (missing file
       or dataset, HDF5 errors); on read success *Value is a
       mallocEC-allocated NUL-terminated string the caller must free.
       Without HDF5 support both are stubs that return false. */
   static bool WriteHDF5StringDataset(void *pHC, const char *Name, const char *Value);
   static bool ReadHDF5StringDataset(const char *FileName, const char *Name, char **Value);

   // static class methods for opening and closing MATLAB contexts
   static void *OpenMATLABContext(const char *format, ... );
   static void CloseMATLABContext(void *pCC);

   // static class variable that, if true, yields a call to
   // ErrExit() whenever the HMatrix(DataFile) or HVector(DataFile)
   // constructor fails. 
   // This is set to true by default, but you can set it to
   // false if you like; in this case, failed constructors
   // will return an HMatrix/HVector with no data and with a 
   // non-NULL value of its ErrMsg field.
   static bool AbortOnIOError;

 private:
   /** workers for the Eig/NSEig/SVD entry points; the buffers they
       fill must have exactly the right dimensions (enforced by the
       public overloads, which ErrExit on mismatches)
    */
   void EigCore(HVector *Lambda, HMatrix *U);
   void NSEigCore(HVector *Lambda, HMatrix *U);
   void SVDCore(HVector *Sigma, HMatrix *U, HMatrix *VT);

 };

// make an unpacked copy of a symmetric/Hermitian matrix
std::unique_ptr<HMatrix> CopyHMatrixUnpacked(HMatrix *Mpacked);

// contatenate A and B to create a new HMatrix
std::unique_ptr<HMatrix> Concat(HMatrix *A, HMatrix *B, int How=LHM_HORIZONTAL);

// make a sorted copy of a matrix
std::unique_ptr<HMatrix> SortHMatrix(HMatrix *M, std::vector<int> SortColumns, 
                                 std::vector<char> SortType);

// return a matrix with given properties, using an optional
// user-supplied candidate if it matches, or allocating a new one
// if not (in which case the candidate is deallocated if non-null)
HMatrix *CheckHMatrix(HMatrix *M, int NR, int NC, int RealComplex, const char *Context=nullptr);
HMatrix *CheckHMatrix(HMatrix *M, HMatrix *M0, const char *Context=nullptr);

/***************************************************************/
/** SMatrix class definition
 */
/***************************************************************/
class SMatrix
 { 
  public:  

    // constructor / destructor 
    // NR x NC matrix, nnz_row = approximate mean #nonzeros/row (0 is ok)
    SMatrix(int NR, int NC, int RealComplex = LHM_REAL);
    ~SMatrix();

    SMatrix(const char *FileName, char *MatrixName);

    void ExportToHDF5(void *pHC, const char *format, ...);
    void ExportToHDF5(const char *FileName, const char *format, ...);
    void ImportFromHDF5(const char *FileName, const char *Name);
    void ReadFromFile(const char *FileName, int FileType, const char *Options);

    // return the number of nonzero entries in a given row
    int GetNNZ(int nr) const;

    bool isNZ(int nr, int nc) const;

    void Zero();

    // return pointers to arrays of column indices and nonzero 
    // entries for a given row
    int GetRow(int nr, int **pColIndices, void **NZEntries);

    // like GetRow() but actually fills in user-allocated arrays
    int GetRowEntries(int nr, int *ColIndices, void *NZEntries);

    cdouble GetEntry(int nr, int nc) const;
    double GetEntryD(int nr, int nc) const { return real(GetEntry(nr,nc)); }

    // MX = S * X
    cdouble Apply(HVector *X, HVector *MX);
    double ApplyD(HVector *X, HVector *MX);
    std::unique_ptr<HVector> Apply(HVector *X); // returns newly allocated MX
    void Apply(HMatrix *X, HMatrix *MX);
    std::unique_ptr<HMatrix> Apply(HMatrix *X);

    // compute vector-matrix-vector product X'*this*Y
    cdouble BilinearProduct(HVector *X, HVector *Y=nullptr);
    double BilinearProductD(HVector *X, HVector *Y=nullptr);

    // matrix assembly:
    //     BeginAssembly(estimate of # nonzero entries)
    //        ... SetEntry/AddEntry is fastest in order of rows!
    //     EndAssembly()
    void BeginAssembly(int est_nnz = 0 /* default: allocate on fly */);
    void EndAssembly();
    void SetEntry(int nr, int nc, cdouble Entry);
    void AddEntry(int nr, int nc, cdouble Entry,
		  bool compress = true);
    // (set compress = false to be faster (much faster for dense rows),
    //  but wastes matrix space if called multiple times for same nr & nc)

 // private:
    int NR, NC;       // number of rows, cols
    int nnz, nnz_alloc;      // total # entries, and total allocated
    int RealComplex;
    int cur_nr; // last-added row, during assembly, or NR+1 otherwise

    // data storage is CSR (compressed sparse row) format:
    //   for nr-th row, we get i = RowStart[nr], iend = RowStart[nr+1],
    //   and entries are M[i..iend-1] for col indices ColIndices[i..iend-1]
    int *RowStart; // if non-NULL, array of length NR+1
    double *DM; cdouble *ZM; // if non-NULL, array of length nnz_alloc
    int *ColIndices; // if non-NULL, array of length nnz_alloc

    char *ErrMsg;

 private:
    void Reallocate(int nnz_alloc); // internal allocation function
    int MakeEntry(int nr, int nc, bool force_new); // internal function to allocate entries
 };

#endif
