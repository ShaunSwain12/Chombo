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

#include "FourthOrderPatchInterp.H"
#include "BoxIterator.H"
#include <vector>
#include <climits>
#include "NamespaceHeader.H"

//////////////////////////////////////////////////////////////////////////////
// Constructor - set up some defaults
FourthOrderPatchInterp::FourthOrderPatchInterp()
{
  m_defined = false;
  m_isCoarseBoxSet = false;
  m_pvPoints = 0;
}

//////////////////////////////////////////////////////////////////////////////
// Destructor - free up storage
FourthOrderPatchInterp::~FourthOrderPatchInterp()
{
  if (m_defined)
    {
      const Box& stencilBox = m_stencils.box();
      for (BoxIterator bit(stencilBox); bit.ok(); ++bit)
        {
          IntVect offset = bit();
          delete m_stencils(offset, 0);
        }
    }
}


//////////////////////////////////////////////////////////////////////////////
// Define the object so that time stepping can begin
void FourthOrderPatchInterp::define(
                                    /// problem domain on this level
                                    const ProblemDomain&      a_domain,
                                    /// refinement ratio between this level and next coarser level
                                    const int&                a_refineCoarse,
                                    /// maximum distance of stencil from domain boundary
                                    const int&        a_maxStencilDist,
                                    /// dimensions that are fixed, not interpolated
                                    Interval               a_fixedDims)
{
  if (m_defined)
    {
      const Box& stencilBox = m_stencils.box();
      for (BoxIterator bit(stencilBox); bit.ok(); ++bit)
        {
          IntVect offset = bit();
          delete m_stencils(offset, 0);
        }
      m_defined = false;
    } 
  m_domain = a_domain;
  m_refineCoarse = a_refineCoarse;
  m_maxStencilDist = a_maxStencilDist;
  m_fixedDims = a_fixedDims;

  IntVect interpUnit = IntVect::Unit;
  m_refineVect = m_refineCoarse * IntVect::Unit;
  for (int dirf = m_fixedDims.begin(); dirf <= m_fixedDims.end(); dirf++)
    {
      interpUnit[dirf] = 0;
      m_refineVect[dirf] = 1;
    }

  m_coarseDomain = coarsen(m_domain, m_refineVect);

  // point-value interpolation is off until definePointValues() is called
  m_pvPoints = 0;
  m_pvWeights.clear();

  m_degree = 3;
  Box stencilBox(-m_maxStencilDist*interpUnit,
                 m_maxStencilDist*interpUnit);
  m_stencils.define(stencilBox, 1);
  for (BoxIterator bit(stencilBox); bit.ok(); ++bit)
    {
      IntVect offset = bit();
      m_stencils(offset, 0) =
        new FourthOrderInterpStencil(offset, m_refineCoarse, m_degree, m_fixedDims);
    }

  // Everything is defined now.
  m_defined = true;
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderPatchInterp::setCoarseBox(const Box& a_coarseBox)
{
  m_coarseBox      = a_coarseBox;
  m_isCoarseBoxSet = true;
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderPatchInterp::setStencil(BaseFab<IntVect>&  a_stencil)
{
  CH_assert(m_defined);
  CH_assert(m_isCoarseBoxSet);

  const Box& coarseDomainBox = m_coarseDomain.domainBox();
  const IntVect& coarseDomainLo = coarseDomainBox.smallEnd();
  const IntVect& coarseDomainHi = coarseDomainBox.bigEnd();
  for (BoxIterator bit(m_coarseBox); bit.ok(); ++bit)
    {
      IntVect ivc = bit();
      // Set IntVect stencilHereFab(ivc, 0).
      // Find distance to coarseDomain boundary
      IntVect dist = IntVect::Zero;
      for (int idir = 0; idir < SpaceDim; idir++)
        {
          if (! m_fixedDims.contains(idir))
            {
              if (! m_coarseDomain.isPeriodic(idir))
                {
                  int offLo = coarseDomainLo[idir] - ivc[idir] - 1;
                  int offHi = coarseDomainHi[idir] - ivc[idir] + 1;
                  if (offLo < 0 && offHi >0) // condition means ivc in coarseDomain
                    {
                      if ((offLo >= -m_maxStencilDist) &&
                          (offHi <= m_maxStencilDist))
                        { // both of these:  very narrow domain, you are in trouble
                          MayDay::Error("FourthOrderFineInterp::define bad boxes");
                        }
                      if (offLo >= -m_maxStencilDist) // -1 or -2
                        dist[idir] = offLo;
                      if (offHi <= m_maxStencilDist) // 1 or 2
                        dist[idir] = offHi;
                      // Otherwise, dist[idir] = 0.
                    }
                }
            }
        }
      a_stencil(ivc, 0) = dist;
    }
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderPatchInterp::interpToFine(/// interpolated solution on this level
                                          FArrayBox&                a_fine,
                                          /// coarse solution
                                          const FArrayBox&          a_coarse,
                                          /// stencils
                                          const BaseFab<IntVect>&   a_stencils)
{
  CH_assert(m_defined);
  CH_assert(m_isCoarseBoxSet);
  for (BoxIterator bit(m_coarseBox); bit.ok(); ++bit)
    {
      IntVect ivc = bit();
      const IntVect& stencilIndex = a_stencils(ivc, 0);
      const FourthOrderInterpStencil& stencil =
        *m_stencils(stencilIndex, 0);
      // Using coarseFab, fill fine cells of fineFab within ivc.
      stencil.fillFine(a_fine, a_coarse, ivc);
    }
}


//////////////////////////////////////////////////////////////////////////////
void FourthOrderPatchInterp::interpToFine(/// interpolated solution on this level
                                          FArrayBox&                a_fine,
                                          /// coarse solution
                                          const FArrayBox&          a_coarse,
                                          /// stencils
                                          const BaseFab<IntVect>&   a_stencils,
                                          /// we fill in fine cells within these coarse cells
                                          const IntVectSet&         a_ivs)
{
  CH_assert(m_defined);
  // CH_assert(m_isCoarseBoxSet);
  for (IVSIterator ivsit(a_ivs); ivsit.ok(); ++ivsit)
    {
      const IntVect& ivc = ivsit();
      const IntVect& stencilIndex = a_stencils(ivc, 0);
      const FourthOrderInterpStencil& stencil =
        *m_stencils(stencilIndex, 0);
      // Using coarseFab, fill fine cells of fineFab within ivc.
      stencil.fillFine(a_fine, a_coarse, ivc);
    }
}

//////////////////////////////////////////////////////////////////////////////
void FourthOrderPatchInterp::interpToFine(/// interpolated solution on this level
                                          FArrayBox&                a_fine,
                                          /// coarse solution
                                          const FArrayBox&          a_coarse,
                                          /// stencils
                                          const BaseFab<IntVect>&   a_stencils,
                                          /// we fill in fine cells within these coarse cells
                                          const Box&                a_coarseBox,
                                          int                       a_srcComp,
                                          int                       a_dstComp,
                                          int                       a_numComp) const
{
  CH_assert(m_defined);
  for (BoxIterator bit(a_coarseBox); bit.ok(); ++bit)
    {
      const IntVect ivc = bit();
      const IntVect& stencilIndex = a_stencils(ivc, 0);
      const FourthOrderInterpStencil& stencil = *m_stencils(stencilIndex, 0);
      stencil.fillFine(a_fine, a_coarse, ivc, a_srcComp, a_dstComp, a_numComp);
    }
}

//////////////////////////////////////////////////////////////////////////////
void FourthOrderPatchInterp::definePointValues(int a_points)
{
  CH_assert(m_defined);
  if (a_points == 0)
    {
      m_pvPoints = 0;
      m_pvWeights.clear();
      return;
    }
  if (a_points != 3 && a_points != 5 && a_points != 7)
    {
      MayDay::Error("FourthOrderPatchInterp::definePointValues: points must be 0, 3, 5 or 7");
    }
  if (m_fixedDims.size() > 0)
    {
      MayDay::Error("FourthOrderPatchInterp::definePointValues: fixed dimensions not supported");
    }
  m_pvPoints = a_points;
  const int n = m_pvPoints;
  const int m = n / 2;
  const int r = m_refineCoarse;
  m_pvWeights.resize(r * n * n);
  for (int q = 0; q < r; q++)
    {
      // fine cell centre relative to the centre of its coarse cell,
      // in units of the coarse spacing
      const Real x = (q + 0.5) / Real(r) - 0.5;
      for (int shift = -m; shift <= m; shift++)
        {
          Real* w = &m_pvWeights[(q * n + (shift + m)) * n];
          for (int k = 0; k < n; k++)
            {
              const Real ok = shift - m + k;
              Real wk = 1.;
              for (int l = 0; l < n; l++)
                {
                  if (l == k) continue;
                  const Real ol = shift - m + l;
                  wk *= (x - ol) / (ok - ol);
                }
              w[k] = wk;
            }
        }
    }
}

//////////////////////////////////////////////////////////////////////////////
void FourthOrderPatchInterp::interpPointValues(/// interpolated solution on this level
                                               FArrayBox&                a_fine,
                                               /// coarse solution
                                               const FArrayBox&          a_coarse,
                                               /// we fill in fine cells within these coarse cells
                                               const Box&                a_coarseRegion,
                                               int                       a_srcComp,
                                               int                       a_dstComp,
                                               int                       a_numComp) const
{
  CH_assert(m_defined);
  CH_assert(m_pvPoints > 0);
  const int r = m_refineCoarse;
  const int n = m_pvPoints;
  const int m = n / 2;

  Box fineRegion = refine(a_coarseRegion, r);
  fineRegion &= a_fine.box();
  if (fineRegion.isEmpty() || a_numComp <= 0)
    {
      return;
    }

  // For each direction and each fine index in fineRegion: the first coarse
  // sample of its stencil and its weights.  The stencil is centred on the
  // coarse cell containing the fine cell, shifted inside the coarse domain
  // in non-periodic directions.
  const Box& coarseDomainBox = m_coarseDomain.domainBox();
  int nf[SpaceDim];                 // fine extent
  int cLo[SpaceDim], nc[SpaceDim];  // coarse samples needed
  std::vector<int> base[SpaceDim];
  std::vector<const Real*> wts[SpaceDim];
  for (int d = 0; d < SpaceDim; d++)
    {
      const int flo = fineRegion.smallEnd(d);
      nf[d] = fineRegion.size(d);
      base[d].resize(nf[d]);
      wts[d].resize(nf[d]);
      int cmin = INT_MAX;
      int cmax = INT_MIN;
      for (int jj = 0; jj < nf[d]; jj++)
        {
          const int j = flo + jj;
          const int ic = (j >= 0) ? j / r : -((-j + r - 1) / r);
          const int q = j - ic * r;
          int shift = 0;
          if (!m_coarseDomain.isPeriodic(d))
            {
              const int lo = coarseDomainBox.smallEnd(d);
              const int hi = coarseDomainBox.bigEnd(d);
              if (ic - m < lo) shift = lo - (ic - m);
              if (ic + m > hi) shift = hi - (ic + m);
              if (ic + shift - m < lo || ic + shift + m > hi)
                {
                  MayDay::Error("FourthOrderPatchInterp::interpPointValues: coarse domain narrower than stencil");
                }
            }
          base[d][jj] = ic + shift - m;
          wts[d][jj] = &m_pvWeights[(q * n + (shift + m)) * n];
          cmin = std::min(cmin, base[d][jj]);
          cmax = std::max(cmax, base[d][jj] + n - 1);
        }
      cLo[d] = cmin;
      nc[d] = cmax - cmin + 1;
    }
  {
    IntVect lo, hi;
    for (int d = 0; d < SpaceDim; d++)
      {
        lo[d] = cLo[d];
        hi[d] = cLo[d] + nc[d] - 1;
      }
    if (!a_coarse.box().contains(Box(lo, hi)))
      {
        MayDay::Error("FourthOrderPatchInterp::interpPointValues: coarse data do not cover the stencil (too few coarse ghost cells, or grid_buffer_size too small)");
      }
  }

  // Strides of a_coarse.
  const Box& cbox = a_coarse.box();
  long cStride[SpaceDim];
  {
    long stride = 1;
    for (int d = 0; d < SpaceDim; d++)
      {
        cStride[d] = stride;
        stride *= cbox.size(d);
      }
  }

  // Work arrays: after pass d, directions 0..d are fine and d+1.. are coarse.
  long size[SpaceDim + 1];
  for (int p = 0; p <= SpaceDim; p++)
    {
      long sz = 1;
      for (int d = 0; d < SpaceDim; d++)
        {
          sz *= (d < p) ? nf[d] : nc[d];
        }
      size[p] = sz;
    }
  std::vector<Real> bufA(size[1]);
  std::vector<Real> bufB;
  long maxSize = 0;
  for (int p = 2; p <= SpaceDim; p++) maxSize = std::max(maxSize, size[p]);
  bufB.resize(std::max(maxSize, 1L));
  std::vector<Real> bufC(SpaceDim > 2 ? std::max(maxSize, 1L) : 1L);

  const Box& fbox = a_fine.box();
  long fStride[SpaceDim];
  {
    long stride = 1;
    for (int d = 0; d < SpaceDim; d++)
      {
        fStride[d] = stride;
        stride *= fbox.size(d);
      }
  }

  for (int icomp = 0; icomp < a_numComp; icomp++)
    {
      const Real* const coarse = a_coarse.dataPtr(a_srcComp + icomp);
      // ---- pass 0: interpolate in direction 0, reading a_coarse.
      {
        long outer = size[1] / nf[0];
        const int* const b0 = base[0].data();
        const Real* const* const w0 = wts[0].data();
        for (long o = 0; o < outer; o++)
          {
            // multi-index over directions 1.. in the coarse sample region
            long rem = o;
            long rowOff = (cLo[0] - cbox.smallEnd(0)) * cStride[0];
            for (int d = 1; d < SpaceDim; d++)
              {
                const long id = rem % nc[d];
                rem /= nc[d];
                rowOff += (cLo[d] + id - cbox.smallEnd(d)) * cStride[d];
              }
            const Real* const row = coarse + rowOff - cLo[0] * cStride[0];
            Real* const out = bufA.data() + o * nf[0];
            for (int jj = 0; jj < nf[0]; jj++)
              {
                const Real* const w = w0[jj];
                const Real* const src = row + b0[jj];
                Real val = 0.;
                for (int k = 0; k < n; k++)
                  {
                    val += w[k] * src[k];
                  }
                out[jj] = val;
              }
          }
      }
      // ---- passes 1..SpaceDim-1: contiguous inner loops.
      const Real* in = bufA.data();
      for (int d = 1; d < SpaceDim; d++)
        {
          Real* outBuf = (d % 2 == 1) ? bufB.data() : bufC.data();
          long inner = 1;
          for (int e = 0; e < d; e++) inner *= nf[e];
          long outer = 1;
          for (int e = d + 1; e < SpaceDim; e++) outer *= nc[e];
          const int* const bd = base[d].data();
          const Real* const* const wd = wts[d].data();
          for (long o = 0; o < outer; o++)
            {
              const Real* const inO = in + o * inner * nc[d];
              Real* const outO = outBuf + o * inner * nf[d];
              for (int jj = 0; jj < nf[d]; jj++)
                {
                  Real* const outRow = outO + jj * inner;
                  const Real* const w = wd[jj];
                  const Real* const src0 = inO + (bd[jj] - cLo[d]) * inner;
                  for (long ii = 0; ii < inner; ii++)
                    {
                      outRow[ii] = 0.;
                    }
                  for (int k = 0; k < n; k++)
                    {
                      const Real wk = w[k];
                      const Real* const src = src0 + k * inner;
#pragma omp simd
                      for (long ii = 0; ii < inner; ii++)
                        {
                          outRow[ii] += wk * src[ii];
                        }
                    }
                }
            }
          in = outBuf;
        }
      // ---- copy the result (contiguous over fineRegion) into a_fine.
      Real* const fine = a_fine.dataPtr(a_dstComp + icomp);
      {
        const long rowLen = nf[0];
        const long rows = size[SpaceDim] / rowLen;
        for (long o = 0; o < rows; o++)
          {
            long rem = o;
            long off = (fineRegion.smallEnd(0) - fbox.smallEnd(0)) * fStride[0];
            for (int d = 1; d < SpaceDim; d++)
              {
                const long id = rem % nf[d];
                rem /= nf[d];
                off += (fineRegion.smallEnd(d) + id - fbox.smallEnd(d)) * fStride[d];
              }
            const Real* const src = in + o * rowLen;
            Real* const dst = fine + off;
            for (long ii = 0; ii < rowLen; ii++)
              {
                dst[ii] = src[ii];
              }
          }
      }
    }
}

#include "NamespaceFooter.H"
