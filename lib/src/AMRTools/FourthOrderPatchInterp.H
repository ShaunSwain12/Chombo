#ifdef CH_LANG_CC
/*
 *      _______              __
 *     / ___/ /  ___  __ _  / /  ___
 *    / /__/ _ \/ _ \/  V \/ _ \/ _ \
 *    \___/_//_/\___/_/_/_/_.__/\___/
 *    Please refer to Copyright.txt, in Chombo's root directory.
 */
#endif

#ifndef _FOURTHORDERPATCHINTERP_H_
#define _FOURTHORDERPATCHINTERP_H_

#include "FArrayBox.H"
#include "ProblemDomain.H"
#include "IntVectSet.H"
#include "FourthOrderInterpStencil.H"
#include "NamespaceHeader.H"

/// Fourth-order interpolation in space on a single patch

/**
 */
class FourthOrderPatchInterp
{
public:
  /// Default constructor
  /**
     Object requires define() to be called before all other functions.
   */
  FourthOrderPatchInterp();

  /// Destructor
  /**
     Destroys all objects created by define(). Passed in data references
     of define() are left alone.
   */
  virtual ~FourthOrderPatchInterp();

  /// Actual constructor.
  /**
     Set up object.
   */
  virtual void define(
                      /// problem domain on this level
                      const ProblemDomain&      a_domain,
                      /// refinement ratio between this level and next coarser level
                      const int&                a_refineCoarse,
                      /// maximum distance of stencil from domain boundary
                      const int&        a_maxStencilDist,
                      /// dimensions that are fixed, not interpolated
                      Interval               a_fixedDims = Interval() );

  /// Set the coarse box before calling setStencil or interpToFine.
  /**
   */
  virtual void setCoarseBox(const Box& a_coarseBox);

  /// Set stencil for current coarse box and domain
  /**
      Set a_stencil for m_coarseBox.
   */
  virtual void setStencil(BaseFab<IntVect>&  a_stencil);

  /// Interpolate in space.
  /**
     Interpolate in space to a_fine from a_coarse.
   */
  virtual void interpToFine(/// interpolated solution on this level
                            FArrayBox&                a_fine,
                            /// coarse solution
                            const FArrayBox&          a_coarse,
                            /// stencils
                            const BaseFab<IntVect>&   a_stencils);

  /// Interpolate in space.
  /**
     Interpolate in space to a_fine from a_coarse at
     fine cells within the coarse cells listed in a_ivs.
   */
  virtual void interpToFine(/// interpolated solution on this level
                            FArrayBox&                a_fine,
                            /// coarse solution
                            const FArrayBox&          a_coarse,
                            /// stencils
                            const BaseFab<IntVect>&   a_stencils,
                            /// we fill in fine cells within these coarse cells
                            const IntVectSet&         a_ivs);

  /// Interpolate in space, on a component range, within one coarse box.
  /**
     Same as the default (cell-average) interpToFine(), for the fine cells of
     a_fine within the coarse cells of a_coarseBox, on components
     [a_srcComp, a_srcComp+a_numComp) of a_coarse into
     [a_dstComp, a_dstComp+a_numComp) of a_fine.
     Does not use or change m_coarseBox, so it can be called concurrently.
   */
  void interpToFine(/// interpolated solution on this level
                    FArrayBox&                a_fine,
                    /// coarse solution
                    const FArrayBox&          a_coarse,
                    /// stencils
                    const BaseFab<IntVect>&   a_stencils,
                    /// we fill in fine cells within these coarse cells
                    const Box&                a_coarseBox,
                    int                       a_srcComp,
                    int                       a_dstComp,
                    int                       a_numComp) const;

  /// Switch to interpolation of point values.
  /**
     GRChombo and similar finite-difference codes store point values at cell
     centres, not cell averages.  The default stencils are exact for
     polynomials of degree 3 in the cell-average sense, which makes them
     only second order for point values (error -h^2/8 Laplacian(u) at
     refinement ratio 2).  With a_points = 3, 5 or 7 this object instead
     interpolates point values with a tensor product of a_points-point
     centred Lagrange polynomials (order a_points), shifted inside the
     domain at non-periodic boundaries.  a_points = 0 restores the default.
     Requires a_fixedDims to be empty.
   */
  void definePointValues(int a_points);

  /// Number of points per direction of the point-value stencil, 0 if unused.
  int pointValuePoints() const
  {
    return m_pvPoints;
  }

  /// Half-width of the coarse stencil (in coarse cells).
  int stencilRadius() const
  {
    return (m_pvPoints > 0) ? m_pvPoints / 2 : m_maxStencilDist;
  }

  /// Interpolate point values in space within one coarse box.
  /**
     Fills the fine cells of a_fine that lie in refine(a_coarseRegion), on
     components [a_dstComp, a_dstComp+a_numComp), from components
     [a_srcComp, a_srcComp+a_numComp) of a_coarse, by tensor-product
     Lagrange interpolation, done as SpaceDim one-dimensional passes.
     The result at each fine cell does not depend on a_coarseRegion, so it
     is the same for any decomposition of the region into boxes.
     Requires definePointValues() with a_points > 0.  Thread safe.
   */
  void interpPointValues(/// interpolated solution on this level
                         FArrayBox&                a_fine,
                         /// coarse solution
                         const FArrayBox&          a_coarse,
                         /// we fill in fine cells within these coarse cells
                         const Box&                a_coarseRegion,
                         int                       a_srcComp,
                         int                       a_dstComp,
                         int                       a_numComp) const;

protected:

  /// number of points per direction for point-value interpolation (0: not used)
  int m_pvPoints;

  /// Lagrange weights, index ((q * m_pvPoints + (shift + m_pvPoints/2)) * m_pvPoints + k)
  /// for fine offset q in 0:m_refineCoarse-1 and stencil shift in -m_pvPoints/2:m_pvPoints/2
  Vector<Real> m_pvWeights;

  /// all possible stencils, on (-m_maxStencilDist:+m_maxStencilDist)^SpaceDim
  BaseFab<FourthOrderInterpStencil*> m_stencils;

  /// Problem domain - index space for this level
  ProblemDomain m_domain;

  // m_domain coarsened by m_refineCoarse
  ProblemDomain m_coarseDomain;

  /// Refinement ratio between this level and the next coarser
  int m_refineCoarse;

  /// maximum distance of stencil from domain boundary
  int m_maxStencilDist;

  /// max degree of approximations
  int m_degree;

  /// dimensions that are fixed, not interpolated
  Interval m_fixedDims;

  /// 1 in m_fixedDims, m_refineCoarse in other dimensions
  IntVect m_refineVect;

  /// define() has been called
  bool m_defined;

  /// current coarse box
  Box m_coarseBox;

  /// m_coarseBox is set
  bool m_isCoarseBoxSet;

private:

  // Disallowed for all the usual reasons
  void operator=(const FourthOrderPatchInterp& a_input)
  {
    MayDay::Error("invalid operator");
  }

  // Disallowed for all the usual reasons
  FourthOrderPatchInterp(const FourthOrderPatchInterp& a_input)
  {
    MayDay::Error("invalid operator");
  }
};

#include "NamespaceFooter.H"
#endif
