#ifdef CH_LANG_CC
/*
 *      _______              __
 *     / ___/ /  ___  __ _  / /  ___
 *    / /__/ _ \/ _ \/  V \/ _ \/ _ \
 *    \___/_//_/\___/_/_/_/_.__/\___/
 *    Please refer to Copyright.txt, in Chombo's root directory.
 */
#endif

// #include <cstdio>

#include "FourthOrderFineInterp.H"
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "NamespaceHeader.H"

// Number of chunks to split a_numComp components into, so that
// a_numBoxes * chunks gives every OpenMP thread several tasks even when a
// rank holds fewer patches than threads.
static int fourthOrderFineInterpCompChunks(int a_numBoxes, int a_numComp)
{
  int nthreads = 1;
#ifdef _OPENMP
  nthreads = omp_get_max_threads();
#endif
  if (nthreads <= 1 || a_numBoxes <= 0 || a_numComp <= 1)
    {
      return 1;
    }
  int chunks = (4 * nthreads + a_numBoxes - 1) / a_numBoxes;
  return std::max(1, std::min(chunks, a_numComp));
}
//////////////////////////////////////////////////////////////////////////////
// Constructor - set up some defaults
FourthOrderFineInterp::FourthOrderFineInterp()
{
  m_defined = false;
  m_pointValuePoints = 0;
}

//////////////////////////////////////////////////////////////////////////////
// Destructor - free up storage
FourthOrderFineInterp::~FourthOrderFineInterp()
{
}


//////////////////////////////////////////////////////////////////////////////
// Define the object so that time stepping can begin
void FourthOrderFineInterp::define(/// layout at this level
                                   const DisjointBoxLayout&  a_layout,
                                   /// number of variables
                                   const int&                a_numStates,
                                   /// refinement ratio between this level and next coarser level
                                   const int&                a_refineCoarse,
                                   /// problem domain on this level
                                   const ProblemDomain&      a_domain,
                                   /// width of coarse ghost cell layer with fine cells to be filled in
                                   const int&                a_coarseGhostsFill,
                                   /// dimensions that are fixed, not interpolated
                                   Interval                  a_fixedDims,
                                   /// 0: cell averages; 3, 5, 7: point values
                                   int                       a_pointValuePoints)
{
  CH_TIME("FourthOrderFineInterp::define");
  // Cache data
  m_pointValuePoints = a_pointValuePoints;
  m_domain = a_domain;
  m_refineCoarse = a_refineCoarse;
  m_numStates = a_numStates;
  m_coarseGhostsFill = a_coarseGhostsFill;
  m_fixedDims = a_fixedDims;
  // m_ghostVect = a_ghostVect;

  IntVect interpUnit = IntVect::Unit;
  m_refineVect = m_refineCoarse * IntVect::Unit;
  for (int dirf = m_fixedDims.begin(); dirf <= m_fixedDims.end(); dirf++)
    {
      interpUnit[dirf] = 0;
      m_refineVect[dirf] = 1;
    }

  m_layout = a_layout;
  // petermc, 19 Dec 2008:  prevents crash in case of calling define again
  m_layoutCoarsened = DisjointBoxLayout();
  coarsen(m_layoutCoarsened, m_layout, m_refineVect);

  m_maxStencilDist = 2;
  m_patchInterp.define(m_domain, m_refineCoarse, m_maxStencilDist, m_fixedDims);
  if (m_pointValuePoints > 0)
    {
      m_patchInterp.definePointValues(m_pointValuePoints);
    }

  // Now find m_stencilHere:
  // For each coarse cell whose fine cells will be filled in,
  // figure out which stencil to use.
  IntVect coarseGhostVect = m_coarseGhostsFill * interpUnit;
  // LevelData< BaseFab<IntVect> > m_stencilHere;
  m_stencilHere.define(m_layoutCoarsened, 1, coarseGhostVect);

  DataIterator dit = a_layout.dataIterator();
  for (dit.begin(); dit.ok(); ++dit)
    {
      const Box& coarseBox = m_layoutCoarsened[dit];
      // petermc, 9 Jan 2009:  grow by coarseGhostVect for filling in ghosts
      Box coarseGhostedBox = grow(coarseBox, coarseGhostVect);
      m_patchInterp.setCoarseBox(coarseGhostedBox);

      BaseFab<IntVect>& stencilHereFab = m_stencilHere[dit];
      m_patchInterp.setStencil(stencilHereFab);
    }

  // layers of ghost cells needed to interpolate to fine data,
  // which have m_coarseGhostsFill layers of ghost cells
  // (was hard-wired to 4, enough for the default stencil radius 2 and
  // m_coarseGhostsFill <= 2; wider point-value stencils need more)
  const int ghosts = std::max(4, m_coarseGhostsFill + m_patchInterp.stencilRadius());
  m_ghostVect = ghosts * IntVect::Unit;
  // used only in interpToFine function
  m_coarseData.define(m_layoutCoarsened, m_numStates, m_ghostVect);

  // Everything is defined now.
  m_defined = true;
}


//////////////////////////////////////////////////////////////////////////////
const BaseFab<IntVect>& FourthOrderFineInterp::getStencil(const DataIterator&    a_dit) const
{
  return getStencil(a_dit());
}


//////////////////////////////////////////////////////////////////////////////
const BaseFab<IntVect>& FourthOrderFineInterp::getStencil(const DataIndex&    a_dind) const
{
  CH_assert(m_defined);
  return m_stencilHere[a_dind];
}


//////////////////////////////////////////////////////////////////////////////
LevelData<FArrayBox>& FourthOrderFineInterp::coarsenedFineData()
{
  CH_assert(m_defined);
  return m_coarseData;
}


//////////////////////////////////////////////////////////////////////////////
FourthOrderPatchInterp& FourthOrderFineInterp::patchInterp()
{
  CH_assert(m_defined);
  return m_patchInterp;
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFineInterp::interpToFine(
                                         /// interpolated solution on this level
                                         LevelData<FArrayBox>&         a_fine,
                                         /// coarse solution
                                         const LevelData<FArrayBox>&   a_coarse)
{
  CH_TIME("FourthOrderFineInterp::interpToFine");
  CH_assert(m_defined);

  // Simple copyTo also fills in ghost cells of m_coarseData.
  {
    CH_TIME("FourthOrderFineInterp::interpToFine::copyTo");
    a_coarse.copyTo(m_coarseData);
  }

  // Thread over (patch, component chunk) pairs.
  DataIterator dit = m_layoutCoarsened.dataIterator();
  const int nbox = dit.size();
  const int ncomp = m_numStates;
  const int nchunk = fourthOrderFineInterpCompChunks(nbox, ncomp);
#pragma omp parallel for schedule(dynamic)
  for (int itask = 0; itask < nbox * nchunk; itask++)
    {
      const int ibox = itask / nchunk;
      const int ichunk = itask % nchunk;
      const int comp0 = (ichunk * ncomp) / nchunk;
      const int comp1 = ((ichunk + 1) * ncomp) / nchunk;
      if (comp1 <= comp0) continue;
      const DataIndex dind = dit[ibox];
      const Box& coarseBox = m_layoutCoarsened[dind];
      const FArrayBox& coarseFab = m_coarseData[dind];
      FArrayBox& fineFab = a_fine[dind];
      if (m_pointValuePoints > 0)
        {
          m_patchInterp.interpPointValues(fineFab, coarseFab, coarseBox,
                                          comp0, comp0, comp1 - comp0);
        }
      else
        {
          const BaseFab<IntVect>& stencilHereFab = m_stencilHere[dind];
          m_patchInterp.interpToFine(fineFab, coarseFab, stencilHereFab,
                                     coarseBox, comp0, comp0, comp1 - comp0);
        }
    }
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFineInterp::interpOnPatch(
                                          /// interpolated solution on this level
                                          FArrayBox&            a_fine,
                                          /// coarse solution
                                          const FArrayBox&      a_coarse,
                                          /// index
                                          const DataIterator&   a_dit)
{
  interpOnPatch(a_fine, a_coarse, a_dit());
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFineInterp::interpOnPatch(
                                          /// interpolated solution on this level
                                          FArrayBox&            a_fine,
                                          /// coarse solution
                                          const FArrayBox&      a_coarse,
                                          /// index
                                          const DataIndex&      a_dind)
{
  CH_assert(m_defined);

  const Box& coarseBox = m_layoutCoarsened[a_dind];
  const BaseFab<IntVect>& stencilHereFab = m_stencilHere[a_dind];

  m_patchInterp.setCoarseBox(coarseBox);
  m_patchInterp.interpToFine(a_fine, a_coarse, stencilHereFab);
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFineInterp::interpOnPatch(
                                          /// interpolated solution on this level
                                          FArrayBox&            a_fine,
                                          /// coarse solution
                                          const FArrayBox&      a_coarse,
                                          /// index
                                          const DataIterator&   a_dit,
                                          /// we fill in fine cells within these coarse cells
                                          const IntVectSet&     a_ivs)
{
  interpOnPatch(a_fine, a_coarse, a_dit(), a_ivs);
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFineInterp::interpOnPatch(
                                          /// interpolated solution on this level
                                          FArrayBox&            a_fine,
                                          /// coarse solution
                                          const FArrayBox&      a_coarse,
                                          /// index
                                          const DataIndex&      a_dind,
                                          /// we fill in fine cells within these coarse cells
                                          const IntVectSet&     a_ivs)
{
  CH_assert(m_defined);

  // const Box& coarseBox = m_layoutCoarsened[a_dind];
  const BaseFab<IntVect>& stencilHereFab = m_stencilHere[a_dind];

  // not needed
  // m_patchInterp.setCoarseBox(coarseBox);
  m_patchInterp.interpToFine(a_fine, a_coarse, stencilHereFab, a_ivs);
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFineInterp::interpOnPatch(
                                          /// interpolated solution on this level
                                          FArrayBox&            a_fine,
                                          /// coarse solution
                                          const FArrayBox&      a_coarse,
                                          /// index
                                          const DataIndex&      a_dind,
                                          /// we fill in fine cells within these coarse boxes
                                          const Vector<Box>&    a_coarseBoxes,
                                          int                   a_srcComp,
                                          int                   a_dstComp,
                                          int                   a_numComp) const
{
  CH_assert(m_defined);
  if (m_pointValuePoints > 0)
    {
      for (int ib = 0; ib < a_coarseBoxes.size(); ib++)
        {
          m_patchInterp.interpPointValues(a_fine, a_coarse, a_coarseBoxes[ib],
                                          a_srcComp, a_dstComp, a_numComp);
        }
    }
  else
    {
      const BaseFab<IntVect>& stencilHereFab = m_stencilHere[a_dind];
      for (int ib = 0; ib < a_coarseBoxes.size(); ib++)
        {
          m_patchInterp.interpToFine(a_fine, a_coarse, stencilHereFab,
                                     a_coarseBoxes[ib],
                                     a_srcComp, a_dstComp, a_numComp);
        }
    }
}
#include "NamespaceFooter.H"
