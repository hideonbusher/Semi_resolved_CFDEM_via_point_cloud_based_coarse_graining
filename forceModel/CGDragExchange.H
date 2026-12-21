// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef CGDragExchange_H
#define CGDragExchange_H

#include "CGVoidFraction.H"
#include "forceModel.H"

namespace Foam
{

// Keep a single DEM owner. Gather only the moments of clouds that span
// processor patches, then distribute this model's CFD force to those cells.
class CGDragExchange
{
public:
    enum Kernel { cellDistance12D, markerWeight15D };

private:
    cfdemCloud& cloud_;
    const forceModel& model_;
    const volVectorField& U_;
    const volScalarField& alpha_;
    const Kernel kernel_;
    const CGVoidFraction* mapping_;
    const labelUList& shared_;
    // Six scalars per shared particle: weighted U (3), weight, alpha*V*w, V*w.
    scalarList moments_;
    scalarList forces_;

    void accumulate(const label p, scalar* sums, scalar ds) const
    {
        const scalarField& volumes = cloud_.mesh().V();
        for (label j = 0; j < cloud_.cellsPerParticle()[p][0]; ++j)
        {
            const label cell = cloud_.cellIDs()[p][j];
            if (cell < 0) continue;
            scalar w = cloud_.particleWeights()[p][j];
            if (kernel_ == cellDistance12D)
            {
                const scalar distance = mag(cloud_.mesh().C()[cell] - cloud_.position(p));
                w = Foam::exp(-distance*distance/(8*ds*ds));
                for (direction d = 0; d < 3; ++d)
                    sums[d] += w*U_[cell][d]*alpha_[cell];
                sums[3] += w*alpha_[cell];
            }
            else
            {
                for (direction d = 0; d < 3; ++d)
                    sums[d] += U_[cell][d]*w;
                sums[3] += w;
            }
            sums[4] += alpha_[cell]*w*volumes[cell];
            sums[5] += w*volumes[cell];
        }
    }

    static void sumAll(scalarList& data)
    {
        Pstream::listCombineGather(data, plusEqOp<scalar>());
        Pstream::listCombineScatter(data);
    }

public:
    // Older CFDEM releases register DEM fields centrally and use the
    // three-argument scaleCoeff. Select the host API at compile time.
    template<class SubModel>
    static auto setupCommunication(const SubModel& sub, int)
        -> decltype(sub.setupCommunication(), void())
    {
        sub.setupCommunication();
    }

    static void setupCommunication(const forceSubModel&, long) {}

    template<class SubModel>
    static auto scaleCoeff
    (
        const SubModel& sub, scalar& coeff, scalar& d, scalar& Re, int p
    ) -> decltype(sub.scaleCoeff(coeff, d, Re, p), void())
    {
        sub.scaleCoeff(coeff, d, Re, p);
    }

    template<class SubModel>
    static auto scaleCoeff
    (
        const SubModel& sub, scalar& coeff, scalar& d, const scalar&, int p
    ) -> decltype(sub.scaleCoeff(coeff, d, p), void())
    {
        sub.scaleCoeff(coeff, d, p);
    }

    CGDragExchange
    (
        cfdemCloud& cloud,
        const forceModel& model,
        const volVectorField& U,
        const volScalarField& alpha,
        Kernel kernel
    )
    :
        cloud_(cloud),
        model_(model),
        U_(U),
        alpha_(alpha),
        kernel_(kernel),
        mapping_(CGVoidFraction::unstructuredModel(cloud.voidFractionM())),
        shared_(mapping_ ? mapping_->sharedParticles() : labelUList::null()),
        moments_(6*shared_.size(), 0.0),
        forces_(6*shared_.size(), 0.0)
    {
        if (shared_.empty()) return;
        forAll(shared_, i)
        {
            const label p = shared_[i];
            scalar ds = 2*cloud_.radius(p);
            if (kernel_ == cellDistance12D) model_.forceSubM(0).scaleDia(ds, p);
            accumulate(p, &moments_[6*i], ds);
            if (cloud_.cellIDs()[p][0] < 0) continue;
            // Exclude contributions from any preceding force models.
            for (direction d = 0; d < 3; ++d)
            {
                forces_[6*i+d] = -model_.impForces()[p][d];
                forces_[6*i+3+d] = -model_.expForces()[p][d];
            }
        }
        sumAll(moments_);
    }

    bool unstructured() const { return mapping_ != nullptr; }

    void interpolate(const label p, vector& velocity, scalar& porosity, scalar ds) const
    {
        scalar local[6] = {};
        const label i = shared_.empty() ? -1 : findSortedIndex(shared_, p);
        const scalar* sums = local;
        if (i >= 0) sums = &moments_[6*i];
        else accumulate(p, local, ds);
        if (sums[3] <= 0 || sums[5] <= 0)
        {
            FatalErrorInFunction << "Empty CG support for particle " << p
                << abort(FatalError);
        }
        velocity = vector(sums[0], sums[1], sums[2])/sums[3];
        porosity = sums[4]/sums[5];
    }

    void distributeCFDForces()
    {
        if (shared_.empty()) return;
        forAll(shared_, i)
        {
            const label p = shared_[i];
            if (cloud_.cellIDs()[p][0] < 0) continue;
            for (direction d = 0; d < 3; ++d)
            {
                forces_[6*i+d] += model_.impForces()[p][d];
                forces_[6*i+3+d] += model_.expForces()[p][d];
            }
        }
        sumAll(forces_);
        forAll(shared_, i)
        {
            const label p = shared_[i];
            if (cloud_.cellIDs()[p][0] >= 0 || cloud_.cellsPerParticle()[p][0] <= 1)
                continue;
            // setVectorSum applies each cell's original, unnormalised weight.
            for (direction d = 0; d < 3; ++d)
            {
                model_.impForces()[p][d] += forces_[6*i+d];
                model_.expForces()[p][d] += forces_[6*i+3+d];
            }
        }
    }
};

} // namespace Foam
#endif
