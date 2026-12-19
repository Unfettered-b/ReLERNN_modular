#!/bin/bash
SCRIPT_DIR="/users/mag/bio25/baliga/projects/ReLERNN_modular/ReLERNN"
SIMULATE="${SCRIPT_DIR}/ReLERNN_SIMULATE_POOL"
TRAIN="${SCRIPT_DIR}/ReLERNN_TRAIN_POOL"
PREDICT="${SCRIPT_DIR}/ReLERNN_PREDICT_POOL"
BSCORRECT="${SCRIPT_DIR}/ReLERNN_BSCORRECT"
SEED="42"
MU="1e-8"
URTR="1"
EXAMPLE_DIR="/users/mag/bio25/baliga/projects/ReLERNN_modular/examples"
DIR="${EXAMPLE_DIR}/example_output_pool/"
POOL="${EXAMPLE_DIR}/example.pool"
GENOME="${EXAMPLE_DIR}/genome.bed"
MASK="${EXAMPLE_DIR}/accessibility_mask.bed"

# Simulate data
pixi run ${SIMULATE} \
    --pool ${POOL} \
    --sampleDepth 20 \
    --genome ${GENOME} \
    --mask ${MASK} \
    --projectDir ${DIR} \
    --assumedMu ${MU} \
    --upperRhoThetaRatio ${URTR} \
    --nTrain 13000 \
    --nVali 2000 \
    --nTest 100 \
    --seed ${SEED}

# Train network
pixi run ${TRAIN} \
    --projectDir ${DIR} \
    --readDepth 20 \
    --maf 0.05 \
    --seed ${SEED}

# Predict
pixi run ${PREDICT} \
    --pool ${POOL} \
    --projectDir ${DIR} \
    --seed ${SEED}

# Parametric Bootstrapping
pixi run ${BSCORRECT} \
    --projectDir ${DIR} \
    --seed ${SEED}
