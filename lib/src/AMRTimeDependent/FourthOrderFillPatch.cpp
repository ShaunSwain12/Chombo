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

#include "FourthOrderFillPatch.H"
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "NamespaceHeader.H"

// Append to a_result the parts of a_box that are not in a_cut, as at most
// 2*SpaceDim disjoint boxes.
static void fourthOrderFillPatchBoxMinus(Vector<Box>&  a_result,
                                         const Box&    a_box,
                                         const Box&    a_cut)
{
  Box isect = a_box;
  isect &= a_cut;
  if (isect.isEmpty())
    {
      a_result.push_back(a_box);
      return;
    }
  Box rest = a_box;
  for (int d = 0; d < SpaceDim; d++)
    {
      if (rest.smallEnd(d) < isect.smallEnd(d))
        {
          Box lo = rest;
          lo.setBig(d, isect.smallEnd(d) - 1);
          a_result.push_back(lo);
          rest.setSmall(d, isect.smallEnd(d));
        }
      if (rest.bigEnd(d) > isect.bigEnd(d))
        {
          Box hi = rest;
          hi.setSmall(d, isect.bigEnd(d) + 1);
          a_result.push_back(hi);
          rest.setBig(d, isect.bigEnd(d));
        }
    }
  // what is left of rest is a_box & a_cut: dropped
}

// Replace each box of a_boxes by its parts outside a_cut.
static void fourthOrderFillPatchSubtract(Vector<Box>& a_boxes, const Box& a_cut)
{
  Vector<Box> result;
  for (int i = 0; i < a_boxes.size(); i++)
    {
      fourthOrderFillPatchBoxMinus(result, a_boxes[i], a_cut);
    }
  a_boxes = result;
}

// Number of component chunks so that every thread gets several tasks.
static int fourthOrderFillPatchCompChunks(int a_numBoxes, int a_numComp)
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
FourthOrderFillPatch::FourthOrderFillPatch()
{
  m_defined = false;
  m_timeInterpDefined = false;
}


//////////////////////////////////////////////////////////////////////////////
// Destructor - free up storage
FourthOrderFillPatch::~FourthOrderFillPatch()
{
}


//////////////////////////////////////////////////////////////////////////////
// Define the object so that time stepping can begin
void FourthOrderFillPatch::define(/// layout at this level
                                  const DisjointBoxLayout&  a_thisDisjointBoxLayout,
                                  /// layout at coarser level
                                  const DisjointBoxLayout&  a_coarserDisjointBoxLayout,
                                  /// number of variables
                                  const int&                a_numStates,
                                  /// problem domain on the coarser level
                                  const ProblemDomain&      a_coarseDomain,
                                  /// refinement ratio between this level and the coarser level
                                  const int&                a_refineCoarse,
                                  /// number of layers of ghost cells to fill by interpolation
                                  const int&                a_interpRadius,
                                  /// whether this object is for a fixed time
                                  bool                      a_fixedTime,
                                  /// dimensions that are fixed, not interpolated
                                  Interval                  a_fixedDims,
                                  /// 0: cell averages; 3, 5, 7: point values
                                  int                       a_pointValuePoints)
{
  CH_TIME("FourthOrderFillPatch::define");
  // Cache data
  m_timeInterpDefined = false;
  m_numStates = a_numStates;
  m_coarseDomain = a_coarseDomain;
  m_refineCoarse = a_refineCoarse;
  m_interpRadius = a_interpRadius;
  m_fixedDims = a_fixedDims;

  m_layout = a_thisDisjointBoxLayout;
  m_coarseLayout = a_coarserDisjointBoxLayout;

  m_refineVect = m_refineCoarse * IntVect::Unit;
  for (int dirf = m_fixedDims.begin(); dirf <= m_fixedDims.end(); dirf++)
    {
      m_refineVect[dirf] = 1;
    }

  ProblemDomain fineDomain = refine(m_coarseDomain, m_refineVect);

  // width of ghost layer of coarse cells with fine cells to fill in
  // int ghostCoarsened = ceil(m_interpRadius / m_refineCoarse);
  int ghostsCoarsened = m_interpRadius / m_refineCoarse;
  if (ghostsCoarsened * m_refineCoarse < m_interpRadius) ghostsCoarsened++;

  // FourthOrderFineInterp m_spaceInterpolator;
  m_spaceInterpolator.define(m_layout, m_numStates,
                             m_refineCoarse, fineDomain, ghostsCoarsened,
                             m_fixedDims, a_pointValuePoints);

  if (!a_fixedTime)
    {
      const IntVect& ghostVect =
        m_spaceInterpolator.coarsenedFineData().ghostVect();
      int ghosts = ghostVect[0];
      CH_assert(ghostVect == ghosts * IntVect::Unit);

      // TimeInterpolatorRK4 m_timeInterpolator;
      // we'll need intermediate-time data on ghosted coarsened m_layout
      // (not only ghost cells), and that's exactly what this will give us.
      // FIXME, 4 Oct 2012: time interpolator still isotropic refinement.
      m_timeInterpolator.define(m_layout, m_coarseLayout, fineDomain,
                                m_refineCoarse, m_numStates, ghosts);
      m_timeInterpDefined = true;
    }

  DisjointBoxLayout m_layoutCoarsened;
  coarsen(m_layoutCoarsened, m_layout, m_refineVect);

  // Use m_spaceInterpolator.m_coarseData instead of this.
  // LevelData<FArrayBox> m_coarsenedFineData;
  //  m_coarsenedFineData.define(m_layoutCoarsened,
  //                             m_numStates,
  //                             m_interpRadius * IntVect::Unit);

  // LayoutData<IntVectSet> m_coarsenedGhosts;
  m_coarsenedGhosts.define(m_layoutCoarsened);
  m_coarsenedGhostBoxes.define(m_layoutCoarsened);
  m_hasCoarsenedGhosts.define(m_layoutCoarsened);

  // I copied this code segment from PiecewiseLinearFillPatch::define().
  // We find LayoutData<IntVectSet> m_coarsenedGhosts, using:
  // ProblemDomain m_coarseDomain;
  // DisjointBoxLayout m_layoutCoarsened;
  // int ghostsCoarsened;
  //
  // The set is now built as a short list of disjoint boxes (the ghost shell
  // cut into slabs, minus the other coarsened patches and their periodic
  // images), so that the interpolation can work on boxes.  The set of cells
  // is the same as before.  All the coarsened boxes are collected once, and
  // only those that touch the ghosted patch are subtracted.

  // a box which will determine whether a given box
  // adjoins a periodic boundary
  Box periodicTestBox(m_coarseDomain.domainBox());
  if (m_coarseDomain.isPeriodic())
    {
      for (int idir = 0; idir < SpaceDim; idir++)
        {
          if (m_coarseDomain.isPeriodic(idir))
            periodicTestBox.grow(idir,-1);
        }
    }

  Vector<Box> allCoarsened;
  {
    LayoutIterator litOther = m_layoutCoarsened.layoutIterator();
    for (litOther.begin(); litOther.ok(); ++litOther)
      {
        allCoarsened.push_back(m_layoutCoarsened[litOther]);
      }
  }
  IntVect shiftMult(m_coarseDomain.domainBox().size());

  DataIterator dit = m_layoutCoarsened.dataIterator();
  for (dit.begin(); dit.ok(); ++dit)
    {
      const Box& coarseBox = m_layoutCoarsened[dit];
      Box coarseBoxWithGhosts =
        grow(coarseBox, ghostsCoarsened) & m_coarseDomain;

      // Start from the ghosted coarse box minus the box itself.
      Vector<Box>& ghostBoxes = m_coarsenedGhostBoxes[dit];
      ghostBoxes.clear();
      fourthOrderFillPatchBoxMinus(ghostBoxes, coarseBoxWithGhosts, coarseBox);

      // Subtract the other coarsened fine boxes, since their cells are
      // filled by exchange, and their periodic images.
      const bool checkPeriodic = m_coarseDomain.isPeriodic()
        && !periodicTestBox.contains(coarseBox);
      for (int iother = 0; iother < allCoarsened.size(); iother++)
        {
          const Box& coarseOtherBox = allCoarsened[iother];
          if (coarseOtherBox.intersectsNotEmpty(coarseBoxWithGhosts))
            {
              fourthOrderFillPatchSubtract(ghostBoxes, coarseOtherBox);
            }
          // also need to remove periodic images from list of cells
          // to be filled, since they will be filled through exchange
          // as well
          if (checkPeriodic && !periodicTestBox.contains(coarseOtherBox))
            {
              ShiftIterator shiftIt = m_coarseDomain.shiftIterator();
              for (shiftIt.begin(); shiftIt.ok(); ++shiftIt)
                {
                  IntVect shiftVect = shiftMult*shiftIt();
                  Box shiftedBox(coarseOtherBox);
                  shiftedBox.shift(shiftVect);
                  if (shiftedBox.intersectsNotEmpty(coarseBoxWithGhosts))
                    {
                      fourthOrderFillPatchSubtract(ghostBoxes, shiftedBox);
                    }
                }
            }
          if (ghostBoxes.size() == 0) break;
        }

      IntVectSet& coarsenedGhostsHere = m_coarsenedGhosts[dit];
      coarsenedGhostsHere = IntVectSet();
      for (int ib = 0; ib < ghostBoxes.size(); ib++)
        {
          coarsenedGhostsHere |= ghostBoxes[ib];
        }
      m_hasCoarsenedGhosts[dit] = (ghostBoxes.size() > 0) ? 1 : 0;
    }

  // The time interpolator only needs to work on patches with coarse-fine
  // ghost cells; the others (often most of a level) are skipped.
  if (m_timeInterpDefined)
    {
      Vector<int> active;
      DataIterator ditActive = m_layout.dataIterator();
      for (ditActive.begin(); ditActive.ok(); ++ditActive)
        {
          active.push_back(m_hasCoarsenedGhosts[ditActive()]);
        }
      m_timeInterpolator.setActivePatches(active);
    }

  // Copier for the fixed-time fillInterp, which used to build one per call.
  // Same arguments as the one LevelData::copyTo builds.
  {
    const LevelData<FArrayBox>& coarsenedFineData =
      m_spaceInterpolator.coarsenedFineData();
    m_coarseToCoarsenedCopier.define(m_coarseLayout,
                                     coarsenedFineData.getBoxes(),
                                     coarsenedFineData.ghostVect());
  }

  // Everything is defined now.
  m_defined = true;
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFillPatch::fillInterp(/// interpolated solution on this level
                                      LevelData<FArrayBox>&         a_fineData,
                                      /// time interpolation coefficient, in [0:1]
                                      Real                          a_timeInterpCoeff,
                                      /// starting coarse data component
                                      int                           a_srcComp,
                                      /// starting fine data component
                                      int                           a_dstComp,
                                      /// number of data components to interpolate
                                      int                           a_numComp)
{
  CH_TIME("FourthOrderFillPatch::fillInterp(time)");
  CH_assert(m_defined);
  CH_assert(m_timeInterpDefined);

  const Interval srcInterval(a_srcComp, a_srcComp + a_numComp-1);
  // Requires that m_timeInterpolator already has data from the
  // coarser level giving us the Taylor polynomial.
  m_timeInterpolator.interpolate(m_spaceInterpolator.coarsenedFineData(),
                                 a_timeInterpCoeff, srcInterval);

  // Interpolate to a_fineData from m_spaceInterpolator.coarsenedFineData(),
  // on the given components.
  fillInterpSpaceFromCoarsened(a_fineData, a_srcComp, a_dstComp, a_numComp);
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFillPatch::fillRK4Intermediate(/// intermediate RK4 solution on this level
                                               LevelData<FArrayBox>&         a_fineData,
                                               /// time interpolation coefficient, in [0:1]
                                               Real                          a_timeInterpCoeff,
                                               /// RK4 stage, in 0:3
                                               int                           a_stage,
                                               /// starting coarse data component
                                               int                           a_srcComp,
                                               /// starting fine data component
                                               int                           a_dstComp,
                                               /// number of data components to interpolate
                                               int                           a_numComp)
{
  CH_TIME("FourthOrderFillPatch::fillRK4Intermediate");
  CH_assert(m_defined);
  CH_assert(m_timeInterpDefined);

  const Interval srcInterval(a_srcComp, a_srcComp + a_numComp-1);
  // Requires that m_timeInterpolator already has data from the
  // coarser level giving us the Taylor polynomial.
  m_timeInterpolator.intermediate(m_spaceInterpolator.coarsenedFineData(),
                                  a_timeInterpCoeff, a_stage, srcInterval);

  // Interpolate to a_fineData from m_spaceInterpolator.coarsenedFineData(),
  // on the given components.
  fillInterpSpaceFromCoarsened(a_fineData, a_srcComp, a_dstComp, a_numComp);
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFillPatch::fillInterp(/// interpolated solution on this level
                                      LevelData<FArrayBox>&         a_fineData,
                                      /// solution on coarser level
                                      const LevelData<FArrayBox>&   a_coarseData,
                                      /// starting coarse data component
                                      int                           a_srcComp,
                                      /// starting fine data component
                                      int                           a_dstComp,
                                      /// number of data components to interpolate
                                      int                           a_numComp)
{
  CH_TIME("FourthOrderFillPatch::fillInterp(fixed time)");
  CH_assert(m_defined);

  const Interval srcInterval(a_srcComp, a_srcComp + a_numComp-1);
  const Interval dstInterval(a_dstComp, a_dstComp + a_numComp-1);

  {
    CH_TIME("FourthOrderFillPatch::fillInterp::copyTo");
    if (a_coarseData.disjointBoxLayout() == m_coarseLayout)
      {
        a_coarseData.copyTo(srcInterval,
                            m_spaceInterpolator.coarsenedFineData(),
                            dstInterval,
                            m_coarseToCoarsenedCopier);
      }
    else
      {
        a_coarseData.copyTo(srcInterval,
                            m_spaceInterpolator.coarsenedFineData(),
                            dstInterval);
      }
  }

  // Interpolate to a_fineData from m_spaceInterpolator.coarsenedFineData(),
  // on the given components.
  fillInterpSpaceFromCoarsened(a_fineData, a_srcComp, a_dstComp, a_numComp);
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderFillPatch::fillInterpSpaceFromCoarsened(/// interpolated solution on this level
                                                        LevelData<FArrayBox>&         a_fineData,

                                                        /// starting coarse data component
                                                        int                           a_srcComp,
                                                        /// starting fine data component
                                                        int                           a_dstComp,
                                                        /// number of data components to interpolate
                                                        int                           a_numComp)
{
  CH_TIME("FourthOrderFillPatch::fillInterpSpaceFromCoarsened");
  CH_assert(m_defined);

  const Interval srcInterval(a_srcComp, a_srcComp + a_numComp-1);
  // This should be const, but aliasLevelData doesn't let you do that.
  LevelData<FArrayBox>& coarsenedFineData =
    m_spaceInterpolator.coarsenedFineData();
  LevelData<FArrayBox> coarseCompData;
  aliasLevelData(coarseCompData, &coarsenedFineData, srcInterval);

  const Interval dstInterval(a_dstComp, a_dstComp + a_numComp-1);
  LevelData<FArrayBox> fineCompData;
  aliasLevelData(fineCompData, &a_fineData, dstInterval);

  // Do not fill in all of fineFab:  fill ghost cells only.
  // Thread over (patch with coarse-fine ghosts, component chunk) pairs.
  Vector<DataIndex> patches;
  {
    DataIterator dit = m_layout.dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
      {
        if (m_hasCoarsenedGhosts[dit()])
          {
            patches.push_back(dit());
          }
      }
  }
  const int npatch = patches.size();
  const int nchunk = fourthOrderFillPatchCompChunks(npatch, a_numComp);
#pragma omp parallel for schedule(dynamic)
  for (int itask = 0; itask < npatch * nchunk; itask++)
    {
      const int ipatch = itask / nchunk;
      const int ichunk = itask % nchunk;
      const int comp0 = (ichunk * a_numComp) / nchunk;
      const int comp1 = ((ichunk + 1) * a_numComp) / nchunk;
      if (comp1 <= comp0) continue;
      const DataIndex& dind = patches[ipatch];
      FArrayBox& fineFab = fineCompData[dind];
      const FArrayBox& coarseFab = coarseCompData[dind];
      m_spaceInterpolator.interpOnPatch(fineFab, coarseFab, dind,
                                        m_coarsenedGhostBoxes[dind],
                                        comp0, comp0, comp1 - comp0);
    }
}


//////////////////////////////////////////////////////////////////////////////
TimeInterpolatorRK4& FourthOrderFillPatch::getTimeInterpolator()
{
  CH_assert(m_defined);
  CH_assert(m_timeInterpDefined);
  return m_timeInterpolator;
}

#include "NamespaceFooter.H"
