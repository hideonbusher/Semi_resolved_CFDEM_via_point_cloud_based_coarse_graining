/*---------------------------------------------------------------------------*\
    CFDEMcoupling - Open Source CFD-DEM coupling

    CFDEMcoupling is part of the CFDEMproject
    www.cfdem.com
                                Christoph Goniva, christoph.goniva@cfdem.com
                                Copyright 2009-2012 JKU Linz
                                Copyright 2012-     DCS Computing GmbH, Linz
-------------------------------------------------------------------------------
License
    This file is part of CFDEMcoupling.

    CFDEMcoupling is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    CFDEMcoupling is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with CFDEMcoupling; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Description
    This code is designed to realize coupled CFD-DEM simulations using LIGGGHTS
    and OpenFOAM(R). Note: this code is not part of OpenFOAM(R) (see DISCLAIMER).
\*---------------------------------------------------------------------------*/

#include "error.H"

#include "CGVoidFraction.H"
#include "addToRunTimeSelectionTable.H"
#include <sstream>
#include <string>
#include "dictionary.H"
#include "IOobject.H"
#include "List.H"
#include "word.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(CGVoidFraction, 0);

addToRunTimeSelectionTable
(
    voidFractionModel,
    CGVoidFraction,
    dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
CGVoidFraction::CGVoidFraction
(
    const dictionary& dict,
    cfdemCloud& sm
)
:
    voidFractionModel(dict,sm),
    propsDict_(dict.subDict(typeName + "Props")),
	mesh_(particleCloud_.mesh()),
    verbose_(false),
    procBoundaryCorrection_(propsDict_.lookupOrDefault<Switch>("procBoundaryCorrection", false)),
    periodicx_(propsDict_.lookupOrDefault<Switch>("periodicx", false)),
    periodicy_(propsDict_.lookupOrDefault<Switch>("periodicy", false)),
    periodicz_(propsDict_.lookupOrDefault<Switch>("periodicz", false)),
    TopologyAccel_(propsDict_.lookupOrDefault<Switch>("TopologyAccel", false)),
    unstructured_(propsDict_.lookupOrDefault<Switch>("unstructured", false)),
    alphaMin_(readScalar(propsDict_.lookup("alphaMin"))),
    alphaLimited_(0),
    tooMuch_(0.0),
    interpolation_(false),
    cfdemUseOnly_(false),
    meshx_(TopologyAccel_ && !unstructured_ ? readScalar(propsDict_.lookup("meshx")) : 1),
    meshy_(TopologyAccel_ && !unstructured_ ? readScalar(propsDict_.lookup("meshy")) : 1),
    meshz_(TopologyAccel_ && !unstructured_ ? readScalar(propsDict_.lookup("meshz")) : 1),
    decx_(TopologyAccel_ && !unstructured_ ? readScalar(propsDict_.lookup("decx")) : 1),
    decy_(TopologyAccel_ && !unstructured_ ? readScalar(propsDict_.lookup("decy")) : 1),
    decz_(TopologyAccel_ && !unstructured_ ? readScalar(propsDict_.lookup("decz")) : 1)
{
    if (unstructured_ && TopologyAccel_)
    {
        FatalErrorInFunction
            << "CGProps: unstructured and TopologyAccel cannot both be true. "
            << "Disable TopologyAccel to use unstructured mapping."
            << exit(FatalError);
    }
    maxCellsPerParticle_ = numberOfMarkerPoints;
    //particleCloud_.setMaxCellsPerParticle(29);

    if(alphaMin_ > 1 || alphaMin_ < 0.01){ FatalError<< "alphaMin should be < 1 and > 0.01 !!!" << abort(FatalError); }
    if (propsDict_.found("interpolation")){
        interpolation_=true;
        Warning << "interpolation for CGVoidFraction does not yet work correctly!" << endl;
        //Info << "Using interpolated voidfraction field - do not use this in combination with interpolation in drag model!"<< endl;
    }

    checkWeightNporosity(propsDict_);

    if (propsDict_.found("verbose")) verbose_=true;

    if (propsDict_.found("cfdemUseOnly"))
    {
        cfdemUseOnly_ = readBool(propsDict_.lookup("cfdemUseOnly"));
    }

    // check if settings are consistent with locate model selected
    if (procBoundaryCorrection_)
    {
        if(!(particleCloud_.locateM().type()=="engineIB"))
        {
            FatalError << typeName << ": You are requesting procBoundaryCorrection, this requires the use of engineIB!\n"
                       << abort(FatalError);
        }
    } else {
        if(particleCloud_.locateM().type()=="engineIB")
        {
            FatalError << typeName << ": You are using engineIB, this requires using procBoundaryCorrection=true!\n"
                       << abort(FatalError);
            //Warning << "You are trying to use engineIB, this requires using procBoundaryCorrection=true\n"
            //        << "  procBoundaryCorrection will be used!\n" << endl;
            //procBoundaryCorrection_ = true;
        }//
    }
	
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

CGVoidFraction::~CGVoidFraction()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

label CGVoidFraction::findCellWithFallback
(
    vector& position,
    label seedCellID
) const
{
    label cellID = particleCloud_.locateM().findSingleCell(position, seedCellID);
    if (cellID < 0 && seedCellID >= 0)
    {
        // OpenFOAM's seeded neighbour walk can stop at a local minimum on
        // unstructured meshes, even with treeSearch enabled. An unseeded
        // search checks this rank before considering inward wall correction.
        label noSeed = -1;
        cellID = particleCloud_.locateM().findSingleCell(position, noSeed);
    }
    return cellID;
}

label CGVoidFraction::calculateLocalGridID(
    const vector& subPosition,
    const boundBox& globalBb,
    int meshx, int meshy, int meshz,
    scalar decx_, scalar decy_, scalar decz_) const
{
    // 网格尺寸计算
    scalar dx = (globalBb.max()[0] - globalBb.min()[0]) / meshx; // x 方向网格尺寸
    scalar dy = (globalBb.max()[1] - globalBb.min()[1]) / meshy; // y 方向网格尺寸
    scalar dz = (globalBb.max()[2] - globalBb.min()[2]) / meshz; // z 方向网格尺寸

    // 转换 decx_, decy_, decz_ 为整数
    int decx = static_cast<int>(decx_);
    int decy = static_cast<int>(decy_);
    int decz = static_cast<int>(decz_);

    // 当前处理器编号及在 x, y, z 三个方向的索引
    int procID = Pstream::myProcNo();
    int procX = procID % decx;
    int procY = (procID / decx) % decy;
    int procZ = procID / (decx * decy);

    // 局部处理器负责的网格数量
    int ProMeshNumX = meshx / decx;
    int ProMeshNumY = meshy / decy;
    int ProMeshNumZ = meshz / decz;

    // 局部处理器范围
    scalar localProcessorXMin = globalBb.min()[0] + procX * ProMeshNumX * dx;
    scalar localProcessorXMax = localProcessorXMin + ProMeshNumX * dx;

    scalar localProcessorYMin = globalBb.min()[1] + procY * ProMeshNumY * dy;
    scalar localProcessorYMax = localProcessorYMin + ProMeshNumY * dy;

    scalar localProcessorZMin = globalBb.min()[2] + procZ * ProMeshNumZ * dz;
    scalar localProcessorZMax = localProcessorZMin + ProMeshNumZ * dz;

    // 检查点是否在当前处理器范围内
    if (subPosition[0] < localProcessorXMin || subPosition[0] >= localProcessorXMax ||
        subPosition[1] < localProcessorYMin || subPosition[1] >= localProcessorYMax ||
        subPosition[2] < localProcessorZMin || subPosition[2] >= localProcessorZMax)
    {
        return -1; // 点不在当前处理器范围
    }

    // 计算局部网格索引
    int I = static_cast<int>((subPosition[0] - localProcessorXMin) / dx);
    int J = static_cast<int>((subPosition[1] - localProcessorYMin) / dy);
    int K = static_cast<int>((subPosition[2] - localProcessorZMin) / dz);

    // 根据索引公式计算局部网格 ID
    //return K * (ProMeshNumX * ProMeshNumY) + (ProMeshNumX - 1 - I) * ProMeshNumY + J;
	return K * (ProMeshNumX * ProMeshNumY) + J * ProMeshNumX + I;
}



// Assign each marker once, including clouds straddling processor patches.
// The box is only a local search accelerator. A point inside the global box
// can be outside the physical mesh (for example, at a curved or sloping wall).
void CGVoidFraction::mapCloud
(
    const vector* offsets,
    const label* shell,
    const scalar* weights,
    double** particleWeights,
    double** particleVolumes,
    double** particleV
) const
{
    const label rank = Pstream::myProcNo();
    const label ranks = Pstream::nProcs();
    const label n = particleCloud_.numberOfParticles();
    sharedParticles_.clear();
    if (!n) return;

    const boundBox& domain = mesh_.bounds();
    boundBox local(mesh_.points(), false);
    local.inflate(SMALL);
    const bool periodic[] = {periodicx_, periodicy_, periodicz_};
    const bool wrap = periodic[0] || periodic[1] || periodic[2];

    const auto locate = [&](vector point, label seed) -> label
    {
        if (wrap)
        {
            for (direction d = 0; d < 3; ++d)
            {
                if (!periodic[d]) continue;
                const scalar length = domain.max()[d] - domain.min()[d];
                if (point[d] > domain.max()[d]) point[d] -= length;
                else if (point[d] < domain.min()[d]) point[d] += length;
            }
        }
        return local.contains(point) ? findCellWithFallback(point, seed) : -1;
    };

    // The DEM exchange supplies the same ordered particle array on every rank.
    // Keep slot zero for the centre. Resolve coincident processor-face hits
    // deterministically, and identify clouds needing inter-rank searches.
    labelList centreRank(n, labelMax);
    labelList nearby(n, 0);
    for (label p = 0; p < n; ++p)
    {
        if (!checkParticleType(p)) continue;
        vector centre = particleCloud_.position(p);
        double& id = particleCloud_.cellIDs()[p][0];
        // DEM atom tags can have gaps. Do not locate unused zero-radius slots.
        if (particleRadius(p) <= SMALL)
        {
            id = -1;
            continue;
        }
        if (procBoundaryCorrection_) id = findCellWithFallback(centre, id);
        if (id >= 0) centreRank[p] = rank;
        if (id >= 0 || wrap || local.overlaps(centre, sqr(4*particleRadius(p))))
            nearby[p] = 1;
    }
    if (Pstream::parRun())
    {
        Pstream::listCombineGather(centreRank, minEqOp<label>());
        Pstream::listCombineScatter(centreRank);
        Pstream::listCombineGather(nearby, plusEqOp<label>());
        Pstream::listCombineScatter(nearby);
    }

    const scalarField& volumes = mesh_.V();
    const scalar scaleVol = weight();
    labelList key(numberOfMarkerPoints);
    label cells[numberOfMarkerPoints];
    for (label p = 0; p < n; ++p)
    {
        if (!checkParticleType(p)) continue;
        double* ids = particleCloud_.cellIDs()[p];
        const bool owner = centreRank[p] == rank;
        if (!owner) ids[0] = -1;
        cellsPerParticle_[p][0] = 1;
        particleWeights[p][0] = particleVolumes[p][0] = particleV[p][0] = 0;
        if (centreRank[p] == labelMax) continue;

        const scalar radius = particleRadius(p);
        const scalar volume = Vp(p, radius, scaleVol);
        const vector centre = particleCloud_.position(p);
        const label seed = ids[0];
        if (owner) particleV[p][0] = volume;

        const bool canHit = owner || wrap || local.overlaps(centre, sqr(4*radius));
        const bool distributed = nearby[p] > 1;
        if (!canHit && !distributed) continue;

        // First resolve the original positions. A miss on this rank often
        // belongs to a neighbour and needs no wall correction.
        key = labelMax;
        if (canHit)
        {
            forAll(key, i)
            {
                cells[i] = i == 0 ? seed : locate(centre + radius*offsets[i], seed);
                if (cells[i] >= 0) key[i] = rank;
            }
        }
        if (distributed)
        {
            Pstream::listCombineGather(key, minEqOp<label>());
            Pstream::listCombineScatter(key);
        }

        // All ranks now agree on the missing markers. Choose the fewest
        // inward half-radius steps, breaking ties by rank as in the first pass.
        if (findIndex(key, labelMax) >= 0)
        {
            if (canHit)
            {
                forAll(key, i)
                {
                    if (key[i] != labelMax) continue;
                    vector offset = radius*offsets[i];
                    for (label layer = shell[i]; layer > 0; --layer)
                    {
                        offset *= scalar(layer - 1)/layer;
                        const label cell = layer == 1 ? seed : locate(centre + offset, seed);
                        if (cell >= 0)
                        {
                            cells[i] = cell;
                            key[i] = (shell[i] - layer + 1)*ranks + rank;
                            break;
                        }
                    }
                }
            }
            if (distributed)
            {
                Pstream::listCombineGather(key, minEqOp<label>());
                Pstream::listCombineScatter(key);
            }
        }

        bool shared = false;
        label count = 1;
        forAll(key, i)
        {
            // The centre is the final candidate, so every marker has a hit.
            if (key[i] == labelMax)
            {
                FatalErrorInFunction << "No owner for marker " << i
                    << " of particle " << p << abort(FatalError);
            }
            const label winner = key[i] % ranks;
            if (winner != centreRank[p]) shared = true;
            if (winner != rank) continue;

            const label cell = cells[i];
            const scalar solid = volume*weights[i];
            const scalar alpha = voidfractionNext_[cell] - solid/volumes[cell];
            if (alpha < alphaMin_) tooMuch_ += (alphaMin_ - alpha)*volumes[cell];
            voidfractionNext_[cell] = max(alpha, alphaMin_);

            // Preserve the same local support for void fraction, Us and drag.
            // A non-owner has at most 312 real slots after its -1 sentinel.
            label j = 0;
            while (j < count && ids[j] != cell) ++j;
            if (j == count)
            {
                ids[j] = cell;
                particleWeights[p][j] = particleVolumes[p][j] = 0;
                ++count;
            }
            particleWeights[p][j] += weights[i];
            particleVolumes[p][j] += solid;
        }
        cellsPerParticle_[p][0] = count;
        if (shared) sharedParticles_.append(p);
    }
}


void CGVoidFraction::setvoidFraction(double** const& mask,double**& voidfractions,double**& particleWeights,double**& particleVolumes, double**& particleV) const
{
    if(cfdemUseOnly_)
        reAllocArrays(particleCloud_.numberOfParticles());
    else
        reAllocArrays();
    voidfractionNext_ == dimensionedScalar("one", voidfractionNext_.dimensions(), 1.);//0826
	//for(int aa=0; aa< 1000; aa++)
	//{Info << " aa=" << aa << endl; Info << " voidfractionNext_=" << voidfractionNext_[aa] << endl; }

    vector position(0.,0.,0.);
    label cellID = -1;
    scalar radius(-1.);
    scalar volume(0.);
    scalar cellVol(0.);
    scalar scaleVol= weight();
    scalar scaleRadius = cbrt(porosity());
	scalar ds(0);
    const boundBox& globalBb = particleCloud_.mesh().bounds();

    // Fibonacci shells at half-radius intervals. Keep the same point order
    // and Gaussian weights when moving a marker inwards at a physical wall.
    const label counts[] = {1, 6, 6, 14, 24, 38, 54, 74, 96};
    const scalar phi = (sqrt(5.) - 1)/2;
    vector offsets[numberOfMarkerPoints];
    label shell[numberOfMarkerPoints];
    scalar weights[numberOfMarkerPoints];
    label m = 0;
    label layer = 0;
    for (const label count : counts)
    {
        const scalar r = 0.5*layer;
        const scalar w = 0.130856838989584/count*Foam::exp(-sqr(r)/32.0);
        for (label j = 1; j <= count; ++j, ++m)
        {
            const scalar z = (2.0*j - 1)/count - 1;
            const scalar xy = r*sqrt(1 - sqr(z));
            const scalar angle = 2*M_PI*phi*j;
            offsets[m] = vector(xy*Foam::cos(angle), xy*Foam::sin(angle), r*z);
            shell[m] = layer;
            weights[m] = w;
        }
        ++layer;
    }

    if (unstructured_)
    {
        mapCloud(offsets, shell, weights, particleWeights, particleVolumes, particleV);
    }
    else
    {
        // Both original modes use the same weighting and boundary treatment.
        const auto findLegacyCell = [&](vector& point) -> label
        {
            if (!TopologyAccel_)
                return particleCloud_.locateM().findSingleCell(point, cellID);
            return calculateLocalGridID
            (
                point, globalBb, meshx_, meshy_, meshz_, decx_, decy_, decz_
            );
        };

        for (label index = 0; index < particleCloud_.numberOfParticles(); ++index)
        {

            if (!checkParticleType(index)) continue;

        //if(mask[index][0])
        //{
            // reset

            for(int subcell=0;subcell<cellsPerParticle_[index][0];subcell++)
            {
                particleWeights[index][subcell] = 0.;
                particleVolumes[index][subcell] = 0.;
            }
            particleV[index][0] = 0.;

            cellsPerParticle_[index][0] = 1.;//cellsperparticle是颗粒占据（重叠）的网格数
            position = particleCloud_.position(index);
            cellID = particleCloud_.cellIDs()[index][0];
			radius = particleRadius(index);//particleCloud_.radius(index);
            volume = Vp(index,radius,scaleVol);
            radius *= scaleRadius;
            cellVol = 0.;
            ds = 2*particleCloud_.radius(index);
            //--variables for sub-search
            int nPoints = numberOfMarkerPoints; //numberOfMarkerPoints 头文件定义
            int nNotFound=0,nUnEqual=0,nTotal=0;
            vector offset(0.,0.,0.);
            int cellsSet = 0;
            label cellWithCenter(-1);
			//在OpenFOAM中，label 是一种特定的整数类型，用于标识单元、面、边、点等网格元素的标签
            //label 类型在OpenFOAM中的定义通常是一个32位整数（即int类型），但这可能取决于特定版本或编译选项
			//label 类型的变量是OpenFOAM中用于标识网格元素的一种特殊整数类型，具有上述的特点和用途
			if(procBoundaryCorrection_)
            {
                // switch off cellIDs for force calc if steming from parallel search success
                cellWithCenter = particleCloud_.locateM().findSingleCell(position,cellID);
                particleCloud_.cellIDs()[index][0] = cellWithCenter;
            }
	labelList transffi(313,0);
	int count=0;
	int cc=0;
/*///////////////局部-全局网格ID/////////////////////////////////////////////////////
#include "globalMeshData.H"
#include "globalIndex.H"
const polyMesh& mesh = particleCloud_.mesh();
Foam::globalMeshData globalData(mesh); // 创建 globalMeshData 对象
const Foam::globalIndex& globalCellIndex = globalData.globalBoundaryCellNumbering(); // 获取全局网格编号工具
label globalID = globalCellIndex.toGlobal(cellID);
// 输出结果
Pout << "Processor " << Foam::Pstream::myProcNo()
     << ", Local Cell ID: " << cellID
     << ", Global Cell ID: " << globalID << Foam::endl;
	 	
#include "Pstream.H"
#include "globalMeshData.H"
#include "globalIndex.H"
#include "HashSet.H"

const polyMesh& mesh = particleCloud_.mesh();
const Foam::globalMeshData globalData(mesh);

// 获取全局编号工具
const Foam::globalIndex& globalCellIndex = globalData.globalBoundaryCellNumbering();

// 获取偏移量
const Foam::labelList& ooffsets = const_cast<Foam::globalIndex&>(globalCellIndex).offsets();

Foam::Pout << "Processor " << Foam::Pstream::myProcNo()
           << ", Offsets: " << ooffsets << Foam::endl;


/*for (Foam::label localID = 0; localID < mesh.nCells(); ++localID)
{
    Foam::label globalID = globalCellIndex.toGlobal(localID);

    // 判断当前处理器是否是主处理器
    if (globalCellIndex.whichProcID(globalID) == Foam::Pstream::myProcNo())
    {
        Foam::Pout << "Processor " << Foam::Pstream::myProcNo()
                   << ", Local Cell ID: " << localID
                   << ", Global Cell ID: " << globalID << " (Master)" << Foam::endl;
    }
}*/


/*const polyBoundaryMesh& boundaryMesh = mesh.boundaryMesh();
forAll(boundaryMesh, patchi)
{
    const polyPatch& patch = boundaryMesh[patchi];

    if (isA<processorPolyPatch>(patch))
    {
        const processorPolyPatch& procPatch = refCast<const processorPolyPatch>(patch);
        const labelList& faceCells = procPatch.faceCells();

        // 遍历共享单元
        forAll(faceCells, i)
        {
            Foam::Pout << "Shared Cell ID: " << faceCells[i] << Foam::endl;
        }
    }
}*/

//////////////////////////////////////////////////////////////////
 if (cellID >= 0)  
 {
    cellVol = particleCloud_.mesh().V()[cellID];
	scalar lostweight=0;
  for(int i = 0; i < numberOfMarkerPoints; i++) //遍历所有卫星点，计算所有卫星点的偏移量
  {

//////////////////////////////////////////CGprocess//////////////////////////////////////////////////////////////////						                 
    // locate subPoint
	                vector offset(0.,0.,0.);
					offset = particleRadius(index)*offsets[i];
					scalar distance = mag (offset);
					vector subPosition = particleCloud_.position(index) + offset;
					cellVol = particleCloud_.mesh().V()[cellID];
					scalar wl = 0;
					scalar layerR=0;

		// 对 subPosition 的每个方向进行周期性修正，iDir: 0->x, 1->y, 2->z
		for (int iDir = 0; iDir < 3; iDir++)
		{
 		   // 判断当前方向是否启用周期性边界
 		   bool isPeriodic = false;
 		   if (iDir == 0 && periodicx_)
 		   {
 		       isPeriodic = true;
 		   }
 		   else if (iDir == 1 && periodicy_)
 		   {
 		       isPeriodic = true;
 		   }
 		   else if (iDir == 2 && periodicz_)
 		   {
  		      isPeriodic = true;
 		   }
		
  		    if (isPeriodic)
  		   {
  		      if (subPosition[iDir] > globalBb.max()[iDir])
   		     {
           		 subPosition[iDir] -= (globalBb.max()[iDir] - globalBb.min()[iDir]);
        		}
 		       else if (subPosition[iDir] < globalBb.min()[iDir])
   		     {
   		         subPosition[iDir] += (globalBb.max()[iDir] - globalBb.min()[iDir]);
  		      }
   		    }
		}

	  
					
                        if (i == 0)
						{ wl=0.130856838989584*exp(-distance*distance/(8*ds*ds)); }
					
					else if (i >= 1 && i <= 6)
					{ wl=0.130856838989584/6*exp(-distance*distance/(8*ds*ds)); layerR = 0.5 ;}
				
					    else if (i >= 7 && i <= 12)
						{ wl=0.130856838989584/6*exp(-distance*distance/(8*ds*ds)); layerR = 1 ;}
					
					else if (i >= 13 && i <= 26)
					{ wl=0.130856838989584/14*exp(-distance*distance/(8*ds*ds)); layerR = 1.5 ;}
				
					    else if (i >= 27 && i <= 50)
						{ wl=0.130856838989584/24*exp(-distance*distance/(8*ds*ds)); layerR = 2 ;}
					
					else if (i >= 51 && i <= 88)
					{ wl=0.130856838989584/38*exp(-distance*distance/(8*ds*ds)); layerR = 2.5 ;}
				
					    else if (i >= 89 && i <= 142)
						{ wl=0.130856838989584/54*exp(-distance*distance/(8*ds*ds)); layerR = 3 ;}
					
					else if (i >= 143 && i <= 216)
					{ wl=0.130856838989584/74*exp(-distance*distance/(8*ds*ds)); layerR = 3.5 ;}
				
					    else if (i >= 217 && i <= 312)
						{ wl=0.130856838989584/96*exp(-distance*distance/(8*ds*ds)); layerR = 4 ;}
                    label partCellId = findLegacyCell(subPosition);
     if (verbose_ && index==0)  	 
		 {
				label partCellIdtrue = particleCloud_.locateM().findSingleCell(subPosition,cellID);
                Pout << "partCellId true =" << partCellIdtrue << "--V-S--partCellId TST = " << partCellId <<  endl;
		 }	
////////////////////////////virtual subparticle method liuyuxiang2024.9.16	
    if (partCellId >= 0)  // subPoint is in domain 检查卫星点是不是在计算域内
    {
        // update voidfraction for each particle read
        scalar partCellVol = particleCloud_.mesh().V()[partCellId];//提取这个包含卫星点的单元的体积
        scalar particleVolume = volume*wl;//卫星点加权体积
      
        scalar newAlpha = voidfractionNext_[partCellId]- particleVolume / partCellVol;
		
        if(newAlpha > alphaMin_) voidfractionNext_[partCellId] = newAlpha;
        else
        {
            voidfractionNext_[partCellId] = alphaMin_;
            tooMuch_ += (alphaMin_-newAlpha) * partCellVol;
        }
        cellsSet++;   
//--------set sub weight--------////--------set sub weight--------////--------set sub weight--------////--------set sub weight--------//
        bool createNew = true;
        label storeInIndex=0;
        for(int i=0; i < cellsPerParticle_[index][0] ; i++)
        {
            if(partCellId == particleCloud_.cellIDs()[index][i]) 
            {
                storeInIndex = i;
                createNew = false;
                break;
            }
        }
        if(createNew)
        {
            cellsPerParticle_[index][0] ++;
            storeInIndex = cellsPerParticle_[index][0]-1;
            particleCloud_.cellIDs()[index][storeInIndex] = partCellId;
        }
        particleWeights[index][storeInIndex] += wl; 
        particleVolumes[index][storeInIndex] += particleVolume;  
        particleV[index][0] += particleVolume;	
    }
	if (partCellId < 0) 
	{    
        ////////////////////////////////////////first physical boundary
		if (subPosition[0] > globalBb.max()[0] || subPosition[1] > globalBb.max()[1] || subPosition[2] > globalBb.max()[2] || subPosition[0] < globalBb.min()[0] || subPosition[1] < globalBb.min()[1] || subPosition[2] < globalBb.min()[2])
	    {    
            while (partCellId < 0)//&& iterations < iterationslimit)	//virtual sub-point
            { 
				if (layerR <= 0) //treatment for point inside processor boundary!	(very little)
				{
					break;
				}		
	            for (int ivsp = 0 ; ivsp < 3 ; ivsp++)
	            {
                    offset[ivsp] = offset[ivsp]*(layerR-0.5)/(layerR);// layerR must not be 0
	            }	
	            layerR=layerR-0.5;
	            subPosition = particleCloud_.position(index) + offset;
                partCellId = findLegacyCell(subPosition);
            }
			
			if (partCellId >= 0) //////// move the virtual point into computational domain
			{   
			    scalar partCellVol = particleCloud_.mesh().V()[partCellId];//提取这个包含卫星点的单元的体积
                scalar particleVolume = volume*wl;//卫星点加权体积
                scalar newAlpha = voidfractionNext_[partCellId]- particleVolume / partCellVol;
		        
        	    if(newAlpha > alphaMin_) voidfractionNext_[partCellId] = newAlpha;
        	    else
        	    {
        	        voidfractionNext_[partCellId] = alphaMin_;
        	        tooMuch_ += (alphaMin_-newAlpha) * partCellVol;
        	    }
        	    cellsSet++; 
//--------set sub weight--------////--------set sub weight--------////--------set sub weight--------////--------set sub weight--------//
				bool createNew = true;
 				label storeInIndex=0;
  				for(int i=0; i < cellsPerParticle_[index][0] ; i++)
  				{
    				if(partCellId == particleCloud_.cellIDs()[index][i]) 
    				{
      				    storeInIndex = i;
     				    createNew = false;
      				    break;
     				}
     			}
     			if(createNew)
     			{
      				cellsPerParticle_[index][0] ++;
      				storeInIndex = cellsPerParticle_[index][0]-1;
      				particleCloud_.cellIDs()[index][storeInIndex] = partCellId;
      			}
      			particleWeights[index][storeInIndex] += wl; 
      			particleVolumes[index][storeInIndex] += particleVolume;  
       			particleV[index][0] += particleVolume;
			}
	    }//end physical boundary revision (out of physcial boundary!)
		else // inside the physcial boundary but not on this processor!
		{ 
		    //权重修正，体积分数用reduce准确传递，权重只在该处理器修正
			lostweight= lostweight+wl; //不修正体积分数只修正权重，因为体积分数在后面的reduce处理！！！！！！
		    transffi[cc]=i;
		    cc=cc+1;
		    count=count+1;
		}
    }//end for not main processor (partcellid not found!)
 }// end subpoint loop
    for(int subcellss=0;subcellss<cellsPerParticle_[index][0];subcellss++)
    {
	  particleWeights[index][subcellss]=particleWeights[index][subcellss]/(1-lostweight);
	  particleVolumes[index][subcellss]=particleVolumes[index][subcellss]/(1-lostweight);
    }
	particleV[index][0]=particleV[index][0]/(1-lostweight);
}//end if in cell main processor

	 reduce(transffi, maxOp<List<label>>());// test OK transffi=没找到的partID对应的i（点云次序）
	 reduce(count, maxOp<int>());// test OK transffi=没找到的partID对应的i（点云次序）
if (cellID < 0)
{
	for (cc=0;cc<count;cc++) //在非主处理器上遍历不在主处理器上的卫星点
	{
		int i=transffi[cc]; // transffi存的是i（从小到大），点云次序==等价于主处理器上的i 只是这里的i是没被搜索到的
		vector offset(0.,0.,0.);
		offset = particleRadius(index)*offsets[i];
		scalar distance = mag (offset);
		vector subPosition = particleCloud_.position(index) + offset;
		scalar wl = 0;
		scalar layerR=0;
// 对 subPosition 的每个方向进行周期性修正，iDir: 0->x, 1->y, 2->z
		for (int iDir = 0; iDir < 3; iDir++)
		{
 		   // 判断当前方向是否启用周期性边界
 		   bool isPeriodic = false;
 		   if (iDir == 0 && periodicx_)
 		   {
 		       isPeriodic = true;
 		   }
 		   else if (iDir == 1 && periodicy_)
 		   {
 		       isPeriodic = true;
 		   }
 		   else if (iDir == 2 && periodicz_)
 		   {
  		      isPeriodic = true;
 		   }
		
 		   // 如果该方向为周期性，则进行坐标“包裹”处理
  		    if (isPeriodic)
  		   {
  		      if (subPosition[iDir] > globalBb.max()[iDir])
   		     {
           		 subPosition[iDir] -= (globalBb.max()[iDir] - globalBb.min()[iDir]);
        		}
 		       else if (subPosition[iDir] < globalBb.min()[iDir])
   		     {
   		         subPosition[iDir] += (globalBb.max()[iDir] - globalBb.min()[iDir]);
  		      }
   		    }
		}
                        if (i == 0)
						{ wl=0.130856838989584*exp(-distance*distance/(8*ds*ds)); }
					
					else if (i >= 1 && i <= 6)
					{ wl=0.130856838989584/6*exp(-distance*distance/(8*ds*ds)); layerR = 0.5 ;}
				
					    else if (i >= 7 && i <= 12)
						{ wl=0.130856838989584/6*exp(-distance*distance/(8*ds*ds)); layerR = 1 ;}
					
					else if (i >= 13 && i <= 26)
					{ wl=0.130856838989584/14*exp(-distance*distance/(8*ds*ds)); layerR = 1.5 ;}
				
					    else if (i >= 27 && i <= 50)
						{ wl=0.130856838989584/24*exp(-distance*distance/(8*ds*ds)); layerR = 2 ;}
					
					else if (i >= 51 && i <= 88)
					{ wl=0.130856838989584/38*exp(-distance*distance/(8*ds*ds)); layerR = 2.5 ;}
				
					    else if (i >= 89 && i <= 142)
						{ wl=0.130856838989584/54*exp(-distance*distance/(8*ds*ds)); layerR = 3 ;}
					
					else if (i >= 143 && i <= 216)
					{ wl=0.130856838989584/74*exp(-distance*distance/(8*ds*ds)); layerR = 3.5 ;}
				
					    else if (i >= 217 && i <= 312)
						{ wl=0.130856838989584/96*exp(-distance*distance/(8*ds*ds)); layerR = 4 ;}
        label partCellId = findLegacyCell(subPosition);
        if (partCellId >= 0) // Marker on a remote rank
	  {
        scalar partCellVol = particleCloud_.mesh().V()[partCellId];
        scalar particleVolume = volume*wl;
        scalar newAlpha = voidfractionNext_[partCellId]- particleVolume / partCellVol;
        if(newAlpha > alphaMin_) voidfractionNext_[partCellId] = newAlpha;
        else
        {
            voidfractionNext_[partCellId] = alphaMin_;
            tooMuch_ += (alphaMin_-newAlpha) * partCellVol;
        }
        cellsSet++; //cancel weighting! because the error of array only revise the voidfraction!
	  } 
	}// end subpoint非主处理器卫星点遍历		 
}// end 非主处理器	

	            if (verbose_ && index == 0)
				{
				   scalar sum=0; 
				   for (int lyx = 0; lyx < particleCloud_.cellsPerParticle()[index][0]; lyx++) //kernalcell是颗粒CG域占据的网格次序，storesubcellkernal才是实际的网格id
				   {
				       sum=sum+particleCloud_.particleWeights()[index][lyx]; //debug for mass conservation
                   }
				   Pout << "volume=" << volume << endl; 
				   Pout << "particleWeights[index][0]=" << particleWeights[index][0] << endl;
				   Pout << "particleVolumes[index][0]=" << particleVolumes[index][0] << endl;
				   Pout << "particleV[index][0]=" << particleV[index][0] << endl;
				   Pout << "sum=" << sum << endl;
				}

        } // end loop over particles
    }

    voidfractionNext_.correctBoundaryConditions();
	//for(int aa=0; aa< 1000; aa++)
	//{Info << voidfractionNext_[aa] << " voidfraction=" << endl; }	
    //用于修正或确保 voidfractionNext_ 数组中的值满足边界条件。这可能涉及到边界条件的处理、插值或其他纠正措施
    // reset counter of lost volume
    //if (verbose_) Pout << "Total particle volume neglected: " << tooMuch_<< endl; //输出体积分数被忽略的量，由于存在高于0.1的设置
    //tooMuch_ = 0.;
     if (verbose_)  	 
		 {
			 
			 
		 }
    // bring voidfraction from Eulerian Field to particle array
    //interpolationCellPoint<scalar> voidfractionInterpolator_(voidfractionNext_);
    //scalar voidfractionAtPos(0);

    for(int index=0; index< particleCloud_.numberOfParticles(); index++)
    {
        label cellID = particleCloud_.cellIDs()[index][0];

        if(cellID >= 0)
        {
            voidfractions[index][0] = voidfractionNext_[cellID];
        }
        else
        {
            voidfractions[index][0] = -1.;
        }
    }
  
}

inline double CGVoidFraction::particleRadius(label index) const
{
    return particleCloud_.radius(index);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

