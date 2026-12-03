/* Copyright (C) 2005-2011 M. T. Homer Reid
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
 * scuff-integrate -- simple utility for numerically integrating functions
 *                 -- from samples tabulated in data files, possibly with
 *                 -- additional integrand factors inserted
 *
 * homer reid  -- 5/2012
 *
 */

#include <stdio.h>
#include <stdlib.h>

#include <string.h> 
#include <math.h>
#include <time.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <fenv.h>

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include <memory>
#include <string>
#include <vector>

#include <libhrutil.h>

#include <ScuffCLI.h>
#include <libSGJC.h>
#include <libMDInterp.h>
#include <libscuff.h>

#define II cdouble(0.0,1.0)

using namespace scuff;

#define MAXDATA     21
#define MAXPARMS    20
#define MAXOBJ      9

using ivec = std::vector<int>;
using cvec = std::vector<char>;
using dvec = std::vector<double>;
using zvec = std::vector<cdouble>;

/***************************************************************/
/***************************************************************/
/***************************************************************/
#define HBAROMEGA02 9.491145534e-06
#define BOLTZMANNK 4.36763e-4
double GetThetaFactor(double Omega, double T)
{ 
  if (T==0.0)
   return 0.0;

  double ExpArg = Omega/(BOLTZMANNK*T);
  if (ExpArg>100.0)
   return 0.0;

  return Omega / ( exp(ExpArg) - 1.0 );
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
using IntegrandData = struct IntegrandData
{
  std::unique_ptr<Interp1D> I1D;
  double Temperature=-1.0;
  double TEnvironment=-1.0;
  double PreFactor=0.0;
  FILE *LogFile=nullptr;

};

int Integrand(unsigned ndim, const double *x, void *UserData,
              unsigned fdim, double *fval)
{
  (void )ndim; // unused

  IntegrandData *Data = (IntegrandData *)UserData;
  Interp1D *I1D       = Data->I1D.get();
  double Temperature  = Data->Temperature;
  double TEnvironment = Data->TEnvironment;
  double PreFactor    = Data->PreFactor;
  FILE *LogFile       = Data->LogFile;

  double Omega=x[0];
  I1D->Evaluate(Omega, fval);

  for(unsigned nf=0; nf<fdim; nf++)
   fval[nf]*=PreFactor;

  if (Temperature>=0.0)
   { 
     double DeltaTheta =
      GetThetaFactor(Omega, Temperature)
       -GetThetaFactor(Omega, TEnvironment);

     for(unsigned nf=0; nf<fdim; nf++)
      fval[nf]*=DeltaTheta;
   };

  if (LogFile)
   { fprintf(LogFile,"%e ",Omega);
     for(unsigned nf=0; nf<fdim; nf++)
      fprintf(LogFile,"%e ",fval[nf]);
     fprintf(LogFile,"\n");
   };

  return 0;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
bool Equal(double X, double Y, double RelTol=1.0e-7, double AbsTol=0.0)
{
  if ( fabs(X)<=AbsTol && fabs(Y)<=AbsTol )
   return true;
  double Delta = fabs(X-Y);
  if ( Delta<=AbsTol || Delta<=RelTol*fmax(fabs(X),fabs(Y)) )
   return true;
  return false;
}

/***************************************************************/
/* return true if the values of all parameter columns in       */
/* row nrA equal their counterparts in nrB                     */
/***************************************************************/
bool ParmsMatch(HMatrix *M, int nrA, int nrB,
                int *ParmColumns,int NumParms,
                double RelTol=1.0e-4, double AbsTol=1.0e-6)
{
  for(int np=0; np<NumParms; np++)
   { int nc = ParmColumns[np]-1;
     cdouble zA = M->GetEntry(nrA, nc), zB = M->GetEntry(nrB, nc);
     double dz = abs(zA-zB), Scale=fmin(abs(zA),abs(zB));
     if ( (dz>AbsTol) && (dz>Scale*RelTol) )
      return false;
   };
  return true;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
int main(int argc, char *argv[])
{ 
#ifndef __APPLE__
  feenableexcept(FE_INVALID | FE_OVERFLOW);
#endif

  /***************************************************************/
  /* process command-line arguments.                             */
  /* Note: All column-specification arguments are interpreted as */
  /* ONES-BASED, so leftmost column in a data file is column #1  */
  /* and there is no column 0.                                   */
  /***************************************************************/
  std::string DataFileName;
//
  int FreqColumn=1;
//
  std::vector<int> DataColumns;
  std::vector<std::string> DataNames;
//
  std::vector<int> ParmColumns;
  std::vector<std::string> ParmNames;
//
  int SDColumn=0;
//
  std::string TemperatureFile;
  std::vector<std::string> TempStrings;   // 2 values per occurrence
//
  double PreFactor=0.0;
//
  double AbsTol=0.0;
  double RelTol=1.0e-4;
  double DupAbsTol=0.0;
  double DupRelTol=1.0e-6;
  double FreqRelTol=1.0e-6;
//
  std::string IntegrandFileName;
  std::string OutFileName;

  CLI::App App{"integrate tabulated data over frequency"};
  App.option_defaults()->ignore_case();

  App.add_option("--DataFile", DataFileName, "data file")
     ->required()
     ->take_last();
  App.add_option("--FreqColumn", FreqColumn,
                 "frequency column index in data file")->take_last();
  App.add_option("--xColumn", FreqColumn, "(synonym for --FreqColumn)")->take_last();
  App.add_option("--DataColumn", DataColumns,
                 "data column index in data file")->expected(1, MAXDATA);
  App.add_option("--DataName", DataNames, "name for data column")
     ->expected(1, MAXDATA);
  App.add_option("--ParmColumn", ParmColumns,
                 "parameter column index in data file")->expected(1, MAXPARMS);
  App.add_option("--ParmName", ParmNames, "name of parameter")
     ->expected(1, MAXPARMS);
  App.add_option("--SDColumn", SDColumn,
                 "(source object, dest object) column index in data file")->take_last();
  App.add_option("--TemperatureFile", TemperatureFile,
                 "list of object temperatures")->take_last();
  App.add_option("--Temperature", TempStrings, "set object temperature")
     ->type_size(2)
     ->expected(1, MAXOBJ);
  App.add_option("--PreFactor", PreFactor,
                 "overall multiplicative prefactor")->take_last();
  App.add_option("--IntegrandFile", IntegrandFileName,
                 "name of file for integrand data")->take_last();
  App.add_option("--OutFile", OutFileName, "name of output file")->take_last();
  App.add_option("--DupRelTol", DupRelTol,
                 "relative tolerance for identifying equivalent data points")->take_last();
  App.add_option("--DupAbsTol", DupAbsTol,
                 "absolute tolerance for identifying equivalent data points")->take_last();
  App.add_option("--FreqRelTol", FreqRelTol,
                 "relative tolerance for identifying equivalent frequency points")->take_last();

  if (auto Status=scuff::cli::Parse(App,argc,argv))
   return *Status;

  if (DataFileName.empty())
   { CLI::ValidationError Error("scuff-integrate","--DataFile option is mandatory");
     App.exit(Error);
     return 1;
   };

  /***************************************************************/
  /* auto-detect special known file types and autoset values of  */
  /* input parameters                                            */
  /***************************************************************/
  if( strcasestr(DataFileName.c_str(),".SIFlux") )
   {
     Log("Autodetecting .SIFlux data file...");
     DataColumns.clear();
     DataNames.clear();
     ParmColumns.clear();
     ParmNames.clear();

     ParmColumns.push_back(1); ParmNames.push_back("Geometrical transform");
     FreqColumn     = 2;
     // FUTURE: handle kBloch
     int nc = 3;
     ParmColumns.push_back(nc); ParmNames.push_back("(source, dest)"); nc++;
     SDColumn       = ParmColumns.back();

     DataColumns.push_back(nc); DataNames.push_back("PAbs"); nc++;
     DataColumns.push_back(nc); DataNames.push_back("PRad"); nc++;
     DataColumns.push_back(nc); DataNames.push_back("XForce"); nc++;
     DataColumns.push_back(nc); DataNames.push_back("YForce"); nc++;
     DataColumns.push_back(nc); DataNames.push_back("ZForce"); nc++;
     DataColumns.push_back(nc); DataNames.push_back("XTorque"); nc++;
     DataColumns.push_back(nc); DataNames.push_back("YTorque"); nc++;
     DataColumns.push_back(nc); DataNames.push_back("ZTorque"); nc++;
   }
  else if( strcasestr(DataFileName.c_str(),".SRFlux") )
   {
     Log("Autodetecting .SRFlux data file");
     DataColumns.clear();
     DataNames.clear();
     ParmColumns.clear();
     ParmNames.clear();

     ParmColumns.push_back(1); ParmNames.push_back("Geometrical transform");
     FreqColumn     = 2;
     // FUTURE: handle kBloch
     int nc = 3;
     ParmColumns.push_back(nc); ParmNames.push_back("x"); nc++;
     ParmColumns.push_back(nc); ParmNames.push_back("y"); nc++;
     ParmColumns.push_back(nc); ParmNames.push_back("z"); nc++;
     ParmColumns.push_back(nc); ParmNames.push_back("sourceSurface"); nc++;
     SDColumn       = ParmColumns.back();

     char SC[3]="Sx", TC[4]="Txx";
     for(SC[1]='x'; SC[1]<='z'; SC[1]++)
      { DataNames.push_back(SC);
        DataColumns.push_back(nc); nc++;
      };
     for(TC[1]='x'; TC[1]<='z'; TC[1]++)
      for(TC[2]='x'; TC[2]<='z'; TC[2]++)
       { DataNames.push_back(TC);
         DataColumns.push_back(nc); nc++;
       };
   }
  else if( strcasestr(DataFileName.c_str(),".byXi") )
   {
     Log("Autodetecting .byXi data file");
     ErrExit("--byXi mode not yet implemented");
   };

  /* The autodetect blocks above discard any user-specified column
     options when they fire, exactly as the legacy array-based code
     overwrote them. */
  int NumData    = static_cast<int>(DataColumns.size());
  int nDataNames = static_cast<int>(DataNames.size());
  int NumParms   = static_cast<int>(ParmColumns.size());
  int nParmNames = static_cast<int>(ParmNames.size());

  /***************************************************************/
  /* sanity checks ***********************************************/
  /***************************************************************/
  if (NumData==0)
   { CLI::ValidationError Error("scuff-integrate",
        "you must specify at least one --DataColumn");
     App.exit(Error);
     return 1;
   };
  if (nDataNames!=0 && nDataNames!=NumData)
   { CLI::ValidationError Error("scuff-integrate",
        "numbers of --DataNames and --DataColumns do not agree");
     App.exit(Error);
     return 1;
   };
  if (nParmNames!=0 && nParmNames!=NumParms)
   { CLI::ValidationError Error("scuff-integrate",
        "numbers of --ParmNames and --ParmColumns do not agree");
     App.exit(Error);
     return 1;
   };

  if (nDataNames==0)
   for(int nd=0; nd<NumData; nd++)
    DataNames.push_back(vstrdup("Integral of data #%i\n",nd));
  if (nParmNames==0)
   for(int np=0; np<NumParms; np++)
    ParmNames.push_back(vstrdup("Parameter #%i\n",np));
  

  /***************************************************************/
  /* read in the data and sanity check column specifications     */
  /***************************************************************/
  auto DataMatrix=std::make_unique<HMatrix>(DataFileName.c_str());
  int NR = DataMatrix->NR;
  int NC = DataMatrix->NC;
  /* the column-specification options refer to columns, so their valid
     range is bounded by the number of columns NC (not rows NR) */
  if ( ! (1<=FreqColumn && FreqColumn<=NC) )
   ErrExit("--FreqColumn not in range [1,%i]",NC);
  for(int np=0; np<NumParms; np++)
   if ( ! (1<=ParmColumns[np] && ParmColumns[np]<=NC) )
    ErrExit("--ParmColumn %i not in range [1,%i]",ParmColumns[np],NC);
  for(int nd=0; nd<NumData; nd++)
   if ( ! (1<=DataColumns[nd] && DataColumns[nd]<=NC) )
    ErrExit("--DataColumn %i not in range [1,%i]",DataColumns[nd],NC);

  /***************************************************************/
  /* sort by parameter values, then by frequency                 */
  /***************************************************************/
  ivec SortColumns(NumParms+1);
  for(int n=0; n<NumParms; n++)
   SortColumns[n]=ParmColumns[n]-1;
  SortColumns[NumParms]=FreqColumn-1; 
  DataMatrix->Sort(SortColumns);

  /***************************************************************/
  /* look at the source/dest index (if present) to figure out how*/
  /* many objects are in the geometry                            */
  /***************************************************************/
  int NSource=1, NDest=0;
  if (SDColumn)
   for(int nr=0; nr<DataMatrix->NR; nr++)
    { int SD = (int)DataMatrix->GetEntryD(nr, SDColumn-1);
      if (SD<11 || SD>99)
       ErrExit("%s:%i: invalid SDColumn %i",DataFileName.c_str(),nr,SD);
      int SourceIndex = SD/10, DestIndex=SD%10;
      if (NSource < SourceIndex) NSource=SourceIndex;
      if (NDest   < DestIndex  ) NDest=DestIndex;
    };
  if (NDest==0) NDest=1;

  /***************************************************************/
  /* process temperature specifications if any.                  */
  /* TemperatureMatrix column  0     = environment temperatures  */
  /* TemperatureMatrix columns 1..NO = object 1..NO temperatures */
  /***************************************************************/
  std::unique_ptr<HMatrix> TemperatureMatrix;
  if ( !TemperatureFile.empty() )
   { if (TempStrings.size()>0)
      ErrExit("--Temperature is incompatible with --TemperatureFile");
     TemperatureMatrix   = std::make_unique<HMatrix>(TemperatureFile.c_str());
     if ( TemperatureMatrix->NC != (NSource+1) )
      ErrExit("Data file %s describes %i objects, but temperature file %s describes environment plus %i objects",
               DataFileName.c_str(), NSource, DataFileName.c_str(), TemperatureMatrix->NC-1);
   }
  else if ( TempStrings.size()>0 )
   {
     TemperatureMatrix   = std::make_unique<HMatrix>(1,NSource+1);

     for(size_t nts=0; nts<TempStrings.size()/2; nts++)
      { int Index; 
        int Status=sscanf(TempStrings[2*nts+0].c_str(),"%i",&Index); // NOLINT(bugprone-unchecked-string-to-number-conversion) -- Status checked below
        if (Status!=1 || Index<0 || Index>NSource)
         ErrExit("invalid object index %s",TempStrings[2*nts+0].c_str());
        double T;
        Status=sscanf(TempStrings[2*nts+1].c_str(),"%le",&T); // NOLINT(bugprone-unchecked-string-to-number-conversion) -- Status checked below
        if (Status!=1) 
         ErrExit("invalid temperature %s",TempStrings[2*nts+1].c_str());
        TemperatureMatrix->SetEntry(0,Index,T);
      };
     printf("Temperatures: \n");
     printf(" Environment: %e\n",TemperatureMatrix->GetEntryD(0,0));
     for(int ns=0; ns<NSource; ns++)
      printf(" Object %2i  : %e\n",ns+1,TemperatureMatrix->GetEntryD(0,ns+1));
   };
  int NumTemperatures = TemperatureMatrix ? TemperatureMatrix->NR : 1;

  if (PreFactor==0.0)
   PreFactor = (TemperatureMatrix.get()==nullptr) ? 1.0 : HBAROMEGA02;

  /***************************************************************/
  /* NumParmValues is the total number of distinct sets of       */
  /* parameter values.                                           */
  /* The (x,y1,y2,...) data for e.g. the 3rd set of parameter    */
  /* values start on row # RowStarts[2]                          */
  /*      and end on row # RowStarts[3] - 1                      */
  /***************************************************************/
  ivec RowStarts;
  RowStarts.push_back(0);
  if (NumParms)
   for(int nr=1; nr<DataMatrix->NR; nr++)
    if ( !ParmsMatch(DataMatrix.get(),nr,nr-1,ParmColumns.data(),NumParms) )
     RowStarts.push_back(nr);
  RowStarts.push_back(DataMatrix->NR);
  int NumParmValues=static_cast<int>(RowStarts.size()) - 1;
  
  int MaxNumFreqs = RowStarts[1] - RowStarts[0];
  for(int npv=2; npv<NumParmValues; npv++)
   { int ThisNumFreqs=RowStarts[npv]-RowStarts[npv-1];
     if (ThisNumFreqs>MaxNumFreqs)
      MaxNumFreqs=ThisNumFreqs;
   };

  /***************************************************************/
  /* create output file and write preamble ***********************/
  /***************************************************************/
  std::string OutFileNameStr=OutFileName.empty()
   ? std::string(GetFileBase(DataFileName.c_str())) + ".Integrated"
   : OutFileName;
  FILE *OutFile=fopen(OutFileNameStr.c_str(),"a"); // NOLINT(cppcoreguidelines-owning-memory)
  if (!OutFile)
   ErrExit("could not open output file %s",OutFileNameStr.c_str());
  fprintf(OutFile,"# columns: \n");
  int ncol=1;
  for(int np=0; np<NumParms; np++)
   fprintf(OutFile,"# %i   %s\n",ncol++,ParmNames[np].c_str());
  if (TemperatureMatrix)
   { fprintf(OutFile,"# %i: environment temperature \n",ncol++);
     for(int ns=0; ns<NSource; ns++)
      fprintf(OutFile,"# %i: object %i temperature \n",ncol++,ns+1);
   };
  for(int nd=0; nd<NumData; nd++)
   fprintf(OutFile,"# %i   integral of %s\n",ncol++,DataNames[nd].c_str());

  /***************************************************************/
  /* allocate storage buffers (value-initialized to zero, released */
  /* automatically at scope exit)                                  */
  /***************************************************************/
  dvec XValues(MaxNumFreqs);
  dvec YValues(static_cast<size_t>(MaxNumFreqs)*static_cast<size_t>(NumData));

  dvec Result(NumData);
  dvec Error(NumData);

  /* array to accumulate contributions of all source objects to */
  /* quantities for individual destination objects              */
  dvec TotalByDest(NSource>1
   ? static_cast<size_t>(NDest)*static_cast<size_t>(NumTemperatures)*static_cast<size_t>(NumData)
   : 0);
     
  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  for(int npv=0; npv<NumParmValues; npv++)
   {
     int NR0=RowStarts[npv];

     int SourceObject=-1, DestObject=-1;
     if (NSource>1)
      { int SD = (int)DataMatrix->GetEntryD(NR0, SDColumn-1);
        SourceObject = SD/10;
        DestObject   = SD%10;
      };

     // populate arrays of x,y points for this set of parameter vals
     // (collapsing equal consecutive frequency values, which would
     //  otherwise leave Interp1D with a singular interpolation cell)
     int NSamples=0;
     for(int nr=RowStarts[npv]; nr<RowStarts[npv+1]; nr++)
      {
        double ThisFreq=DataMatrix->GetEntryD(nr, FreqColumn-1);
        if (NSamples>0 && Equal(ThisFreq, XValues[NSamples-1], FreqRelTol))
         continue;
        XValues[NSamples]=ThisFreq;
        for(int nd=0; nd<NumData; nd++)
         YValues[NSamples*NumData + nd]=DataMatrix->GetEntryD(nr, DataColumns[nd]-1);
        NSamples++;
      };
     double MinFreq = XValues[0], MaxFreq = XValues[NSamples-1];
     if (NumParms>0)
      { Log("Integrating for parm values { ");
        for(int np=0; np<NumParms; np++)
         LogC("%g ",DataMatrix->GetEntryD(NR0,ParmColumns[np]-1));
        LogC("}");
      };
     Log("  %i data points in range (%e,%e)\n",NSamples,MinFreq,MaxFreq);
       
     if (NSamples<2)
      ErrExit("%s: only %i distinct frequency sample(s) in rows %i..%i for parm values "
              "{...} (see log above); frequency integration requires at least 2 "
              "distinct samples per parameter set. Check the data file, the "
              "--FreqRelTol option, and (for .SIFlux.DSI* files) the list of "
              "frequencies at which DSI data was written.",
              DataFileName.c_str(),NSamples,RowStarts[npv]+1,RowStarts[npv+1]);

     /***************************************************************/
     /* initialize interpolator                                     */
     /***************************************************************/
     IntegrandData MyID;
     MyID.I1D=std::make_unique<Interp1D>(XValues.data(), YValues.data(), NSamples, NumData);
     MyID.PreFactor    = PreFactor;
  
     /***************************************************************/
     /* evaluate integrals at all temperature combinations          */
     /***************************************************************/
     for(int nTemp=0; nTemp<NumTemperatures; nTemp++)
      { 
        if (TemperatureMatrix)
         { MyID.TEnvironment = TemperatureMatrix->GetEntryD(nTemp,0);
           /* SourceObject is 1-based (SDColumn entries are 10*src+dest with
              src,dest >= 1) and column 0 of TemperatureMatrix is the
              environment, so object #n lives in column n. Reading column
              SourceObject+1 here both read the wrong object's temperature
              (yielding vanishing integrals when it coincided with the
              environment temperature) and ran off the end of the matrix
              for the highest-index source object. */
           MyID.Temperature  = TemperatureMatrix->GetEntryD(nTemp,SourceObject);
         };
           
        MyID.LogFile=nullptr;
#if 0
        if (IntegrandFileName)
         { MyID.LogFile=fopen(IntegrandFileName,"a");
           fprintf(MyID.LogFile,"\n\n");
           for(int np=0; np<
             if (TemperatureMatrix)
               { fprintf(MyID.LogFile,"# environment / object temperatures: ");
                 fprintf(MyID.LogFile,"%e ",MyID.TEnvironment);
                 for(int no=0; no<NumObjects; no++)
                  fprintf(MyID.LogFile,"%e ",TemperatureMatrix->GetEntryD(nTemp,no+1));
                 fprintf(MyID.LogFile,"\n");
               };
            };
#endif

        /*--------------------------------------------------------------*/
        /*- evaluate the integral --------------------------------------*/
        /*--------------------------------------------------------------*/
        pcubature(NumData, Integrand, (void *)&MyID, 1,
 	          &MinFreq, &MaxFreq, 0, AbsTol, RelTol,
 	          ERROR_INDIVIDUAL, Result.data(), Error.data());

        if (MyID.LogFile)
         { fclose(MyID.LogFile);
           MyID.LogFile=nullptr;
         };

        /*--------------------------------------------------------------*/
        /*- write results to .Integrated file                          -*/
        /*--------------------------------------------------------------*/
        int EffectiveNumParms = NumParms - (SDColumn ? 1 : 0);
        for(int np=0; np<EffectiveNumParms; np++)
         fprintf(OutFile,"%e ",DataMatrix->GetEntryD(NR0,ParmColumns[np]-1));
        if (SDColumn)
         fprintf(OutFile,"%i%i ",SourceObject,DestObject);
        if (TemperatureMatrix)
         for(int nc=0; nc<TemperatureMatrix->NC; nc++)
          fprintf(OutFile,"%e ",TemperatureMatrix->GetEntryD(nTemp,nc));
        for(int nd=0; nd<NumData; nd++)
         fprintf(OutFile,"%e ",Result[nd]);
        fprintf(OutFile,"\n");
        fflush(OutFile);
  
        /*--------------------------------------------------------------*/
        /*- accumulate per-destination-object totals and print when we -*/
        /*- have added the contributions of all source objects         -*/
        /*- (SourceObject is 1-based, so the last source is #NSource;  -*/
        /*-  TotalByDest is zeroed on allocation and its per-object    -*/
        /*-  slots are re-zeroed here after each set of totals is      -*/
        /*-  written, so that totals restart from zero for the next    -*/
        /*-  geometrical transformation)                               -*/
        /*--------------------------------------------------------------*/
        if (NSource>1)
         {
           int EffDestObject = (DestObject==0 ? 0 : DestObject-1);
           int Offset=EffDestObject*NumTemperatures*NumData + nTemp*NumData;
           for(int nd=0; nd<NumData; nd++)
            TotalByDest[Offset + nd] += Result[nd];

           if (SourceObject==NSource)
            { for(int np=0; np<NumParms-1; np++)
               fprintf(OutFile,"%e ",DataMatrix->GetEntryD(NR0,ParmColumns[np]-1));
              fprintf(OutFile,"0%i ",DestObject);
              if (TemperatureMatrix)
               for(int nc=0; nc<TemperatureMatrix->NC; nc++)
                fprintf(OutFile,"%e ",TemperatureMatrix->GetEntryD(nTemp,nc));
              for(int nd=0; nd<NumData; nd++)
               fprintf(OutFile,"%e ",TotalByDest[Offset+nd]);
              fprintf(OutFile,"\n");
              fflush(OutFile);
              for(int nd=0; nd<NumData; nd++)
               TotalByDest[Offset+nd]=0.0;
            }

         } // if (NSource>1)

      } // for(int nTemp=0; nTemp<NumTemperatures; nTemp++)

     MyID.I1D.reset(); /* release the interpolator for this parameter set */

   } // for(int npv=0; npv<NumParmValues; npv++)

  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  fclose(OutFile);
  printf("Integrated data written to %s.\n",OutFileNameStr.c_str());
  printf("Thank you for your support.\n");
 
}
