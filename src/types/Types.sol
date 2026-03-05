// SPDX-License-Identifier: MIT
pragma solidity ^0.8.24;

import {SD59x18} from "@prb/math/SD59x18.sol";

// ═══════════════════════════════════════════════════════════════════════
// ENUMS
// ═══════════════════════════════════════════════════════════════════════

enum MarketSize {
    SMALL,
    MEDIUM,
    LARGE
}

// ═══════════════════════════════════════════════════════════════════════
// STRUCTS
// ═══════════════════════════════════════════════════════════════════════

/// @notice Snapshot of a trader's prediction position (before and after Gaussian state).
struct Position {
    int128 f_mu;
    int128 f_lambda;
    uint128 f_sigma;
    int128 g_mu;
    int128 g_lambda;
    uint128 g_sigma;
    uint128 collateral;
    address trader;
    uint64 marketId;
    bool settled;
}

/// @notice Full state of a prediction market.
struct Market {
    // Current aggregate Gaussian state
    int128 mu;
    int128 lambda;
    uint128 sigma;
    // CFMM invariant (derived from MarketSize)
    uint128 k_squared;
    // Minimum allowed sigma (derived as initSigma / 10)
    uint128 minSigma;
    // Initial state (for zero-sum verification)
    int128 initialMu;
    int128 initialLambda;
    uint128 initialSigma;
    // Oracle
    address chainlinkFeed;
    uint64 resolutionTime;
    int128 resolvedOutcome;
    bool resolved;
    // Accounting
    uint128 totalCollateralHeld;
}

// ═══════════════════════════════════════════════════════════════════════
// CONSTANTS
// ═══════════════════════════════════════════════════════════════════════

/// @dev √π in SD59x18 (18 decimals)
SD59x18 constant SQRT_PI = SD59x18.wrap(1_772453850905516027);

/// @dev √(2π) in SD59x18
SD59x18 constant SQRT_TWO_PI = SD59x18.wrap(2_506628274631000502);

/// @dev Operation type byte for prediction trades
uint8 constant OP_TRADE = 1;

/// @dev 0.3% open fee (30 basis points)
uint256 constant OPEN_FEE_BPS = 30;

/// @dev 2.5% profit fee (250 basis points)
uint256 constant PROFIT_FEE_BPS = 250;

/// @dev Fee denominator (10_000 = 100%)
uint256 constant FEE_DENOMINATOR = 10_000;

/// @dev Tolerance for first-derivative zero check in min-point verification.
///      1e14 ≈ 1e-4 in real terms — accounts for fixed-point rounding.
SD59x18 constant EPSILON = SD59x18.wrap(1e14);

/// @dev Minimum meaningful position value. Positions with |minValue| below this are rejected.
///      1e12 ≈ 1e-6 in real terms.
SD59x18 constant DUST_THRESHOLD = SD59x18.wrap(1e12);

/// @dev Maximum staleness for Chainlink oracle answers (1 hour)
uint256 constant MAX_STALENESS = 1 hours;

/// @dev Relative tolerance for norm verification (0.1% = 1e15 out of 1e18)
SD59x18 constant NORM_TOLERANCE = SD59x18.wrap(1e15);

/// @dev MarketSize presets for k_squared (SD59x18 scale)
uint128 constant K_SQUARED_SMALL = 1_000e18;
uint128 constant K_SQUARED_MEDIUM = 10_000e18;
uint128 constant K_SQUARED_LARGE = 100_000e18;

// ═══════════════════════════════════════════════════════════════════════
// ERRORS
// ═══════════════════════════════════════════════════════════════════════

error InvalidNorm();
error SigmaTooLow();
error NotCriticalPoint();
error NotMinimum();
error WrongSide();
error DustPosition();
error MarketNotResolved();
error MarketAlreadyResolved();
error ResolutionTooEarly();
error StaleOracle();
error InvalidOracle();
error NotPositionOwner();
error AlreadySettled();
error UnknownOperation();
error MarketResolved();
error InvalidSigma();
error InvalidFeed();
error ResolutionInPast();
error PoolAlreadyRegistered();
