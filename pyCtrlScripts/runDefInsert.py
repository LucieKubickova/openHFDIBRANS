#!/usr/bin/python

#FILE DESCRIPTION=======================================================

# Python script to set up and run bread baking simulations according to 
# custom experiments

# IMPORTS===============================================================
import sys
from OF_caseClass import OpenFOAMCase
import numpy as np
# from meshGeneration import *
# from myAddFcs import *
import re
import matplotlib.pyplot as plt
import os
from mesher import *
from rewriteLambdaBoundary import *

# CASE FOLDERS==========================================================
baseCaseDir = '../tutorials/openHFDIBRANS_insert/' # -- base case for simulation
outFolder = '../ZZ_cases/00_INSERT_/97_VIB_/'
# expDir = os.path.join('..', 'Experiments2026') # -- when comparing experiments

# WHAT TO RUN===========================================================
crtMeshBaseMesh = True
# crtMeshBaseMesh = False

flowRun = True  # -- simulation of flow
# flowRun = False

defRun = True   # -- simulation of deformation
defRun = False

# SIMULATION INPUTS=====================================================
# -- geometry
dA = 0.001

# -- name of the stl for lambda generation
# stlLambda = "geometryHBeam" 
# stlLambda = "geometryOnlyRect"
# stlSoucastLambda = "soucastkaOuterCubeNoInside2.stl"
# stlSoucastLambda = "outlet.stl"
stlInSoucastLambda = "soucastkaOuterCube2"
stlVlozkaLambda = "vlozka"

# -- cluster settings
slurmRun = True
slurmRun = False

# -- boundary and initial conditions
uIn = 0.0001 # -- velocity
lScale = 0.01 # -- for computation of turbulence variables
Iper = 1.0
Iper /= 100
Cmu = 0.09

solidP = 1e7

# -- decomposition
nProc = 2

# -- fields to copy for postProcessing
fldsToCopy = ["T", "U"]

# -- solvers
solverFlow = 'buoyantBoussinesqSimpleHFDIBRANSFoam' 
solverDef = 'solids4Foam' 

# -- numerics
nDefTIters = 5000  # -- number of solid/temperature iterations at each time level
flowEndTime = 1000

# SCRIPT ITSELF (DO NOT EDIT)===========================================                       
# -- create OpenFOAMCase object to change values in dictionaries
baseCase = OpenFOAMCase()
baseCase.loadOFCaseFromBaseCase(baseCaseDir)
baseCase.changeOFCaseDir(outFolder)
baseCase.copyBaseCase()

# -- calculate initial values for turbulence
k0 = 3/2*uIn**2*Iper**2
e0 = Cmu*k0**(3/2)/lScale
o0 = e0/Cmu/k0
n0 = k0/o0
values = [k0, e0, o0, n0]
names = ["k", "epsilon", "omega", "nut"]

# 1) boundary conditions
# -- turbulence variables
ls0 = os.listdir('%s/0.org/'%(baseCase.dir))
for name in names:
    if name in ls0:
        baseCase.setParameters(
            [
                ['0.org/%s'%(name), 'internalField', 'uniform %g' % (values[names.index(name)]),'']
            ]
        )
# -- velocity
baseCase.setParameters(
    [
        ['0.org/U', 'internalField', 'uniform (0 0 0)', '']
    ]
)
baseCase.replace(
    [
        ['0.org/U', ['U_INLETBOT'], ['(0 %g 0)'%uIn]]
    ]
)

# -- solid presure
baseCase.replace(
    [
        ['0.org/D', ['PRESSURE_SOLID'], [str(solidP)]],
    ]
)

# 2) constant/solidProperties
baseCase.setParameters(
    [
        ["constant/solidProperties", 'nCorrectors', str(nDefTIters), ""],
    ]
)

# 3) system/decomposePar
baseCase.setParameters(
    [
        ["system/decomposeParDict", "numberOfSubdomains", str(nProc), ""],
    ]
)

# 4) system/controlDict
baseCase.setParameters(
    [
        ["system/controlDict", "endTime", str(flowEndTime), ""],
    ]
)

# 5) constant/HFDIBDEMDict
baseCase.setParameters(
    [
        ['constant/HFDIBDEMDict', "stlName0", stlInSoucastLambda, ''],
        ['constant/HFDIBDEMDict', "lambdaName0", "lambda0", ''],
        ['constant/HFDIBDEMDict', "stlName1", stlVlozkaLambda, ''],
        ['constant/HFDIBDEMDict', "lambdaName1", "lambda1", ''],
    ]
)

# -- create mesh and lambda field
if crtMeshBaseMesh:
    createMeshInsert(baseCase, -0.05, -0.05, -0.08, 0.05, 0.05, 0.05, dA=dA)
    # createMeshInsert(baseCase,   -0.15, 0, -0.1, 0.15, 0.1, 0.1, dA=0.01)
    baseCase.runCommands(
        [
            'blockMesh > log.blockMesh',
            'mkdir -p 0',
            'cp -rf 0.org/* 0/',
            'snappyHexMesh -overwrite > log.snappyHexMesh',
            'generateLambda -stlKey stlName0 -lambdaKey lambdaName0 > log.generateLambda',
            'invertLambda -lambdaKey lambdaName0 > log.invertLambda',
            'generateLambda -stlKey stlName1 -lambdaKey lambdaName1 > log.generateLambda2',
            'combineLambda -lambdaKeyOne lambdaName0 -lambdaKeyTwo lambdaName1 > log.combineLambda', 
            'createLambdaBoundary > log.createLambdaBoundary',
            'createPatch -overwrite -dict system/createPatchDictNewPatch > log.createPatch',
        ]
    )
    rewriteBoundary('%s/constant/polyMesh/boundary' % (baseCase.dir), '%s/0/lambda' % (baseCase.dir))
    baseCase.runCommands(
        [
            'correctLambdaBoundary > log.correctLambdaBoundary',
            'paraFoam -touch',
            'rm -rf 0/cellLevel 0/pointLevel 0/lambda0 0/lambda1',
        ]
    )

# -- run flow simulation
if flowRun:
    if nProc > 1:
        if slurmRun:
            pass
        else:
            baseCase.runCommands(
                [
                    'decomposePar > log.decomposePar',
                    'foamJob -parallel -screen %s > log.%s' % (solverFlow, solverFlow)
                ]
            )
    else:
        baseCase.runCommands(
            [
                'chmod 755 ./Allclean && chmod 755 ./Allrun-serialAll',
                '%s > log.%s'% (solverFlow, solverFlow),
            ]
        )

# -- run deformation simulation
if defRun:
    baseCase.setParameters(
        [
            ['system/controlDict', 'endTime', str(flowEndTime + 1),''],
        ]
    )
    if nProc > 1:
        baseCase.updateTimesParallel()
        latestTimeOld = baseCase.latestParTime
        if slurmRun:
            pass
        else:
            baseCase.runCommands(
                [
                    'mkdir %g' % (baseCase.latestParTime),
                    'cp 0.org/D %g/'% (baseCase.latestParTime),
                    'decomposePar -fields > log.decomposeParFields',
                    'foamJob -parallel -screen %s > log.%s' % (solverDef, solverDef)
                ]
            )
        for procI in range(nProc):
            baseCase.updateTimesParallel()
            for fldToCopy in fldsToCopy:
                baseCase.runCommands(
                    [
                        'cp processor%d/%g/%s processor%d/%g' % (procI, latestTimeOld, fldToCopy, procI, baseCase.latestParTime)
                    ]
                )
    else:
        baseCase.updateTimes()
        latestTimeOld = baseCase.latestTime
        baseCase.runCommands(
            [
                'cp 0.org/D %g/'% (baseCase.latestTime),
                '%s > log.%s' % (solverDef, solverDef)
            ]
        )
        baseCase.updateTimes()
        for fldToCopy in fldsToCopy:
            baseCase.runCommands(
                [
                    'cp %g/%s %g' % (latestTimeOld, fldToCopy, baseCase.latestTime)
                ]
            )
