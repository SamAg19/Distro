// SPDX-License-Identifier: MIT
pragma solidity ^0.8.24;

import {SD59x18, convert, ZERO} from "@prb/math/SD59x18.sol";
import {SQRT_PI, SQRT_TWO_PI, EPSILON, DUST_THRESHOLD, NORM_TOLERANCE} from "../types/Types.sol";
import {InvalidNorm, NotCriticalPoint, NotMinimum, WrongSide, DustPosition} from "../types/Types.sol";

/// @title GaussianMath
/// @notice Pure math library for Gaussian PDF evaluation and verification.
/// @dev All functions use PRBMath SD59x18 fixed-point arithmetic.
///      The Gaussian is f(x) = λ/(σ·√(2π)) · exp(−(x−μ)²/(2σ²))
///      i.e. f = λ · φ(x; μ, σ) where φ is the standard Normal PDF.
library GaussianMath {
    /// @notice Evaluate f(x) = λ/(σ·√(2π)) · exp(−(x−μ)²/(2σ²))
    function eval(SD59x18 mu, SD59x18 lambda, SD59x18 sigma, SD59x18 x) internal pure returns (SD59x18) {
        SD59x18 amplitude = lambda / (sigma * SQRT_TWO_PI);
        return amplitude * _expTerm(mu, sigma, x);
    }

    /// @notice First derivative: f'(x) = −(x−μ)/σ² · f(x)
    function derivative(SD59x18 mu, SD59x18 lambda, SD59x18 sigma, SD59x18 x) internal pure returns (SD59x18) {
        SD59x18 diff = mu - x;
        SD59x18 sigmaSq = sigma * sigma;
        return (diff / sigmaSq) * eval(mu, lambda, sigma, x);
    }

    /// @notice Second derivative: f''(x) = ((x−μ)²/σ⁴ − 1/σ²) · f(x)
    function secondDerivative(SD59x18 mu, SD59x18 lambda, SD59x18 sigma, SD59x18 x)
        internal
        pure
        returns (SD59x18)
    {
        SD59x18 diff = x - mu;
        SD59x18 sigmaSq = sigma * sigma;
        SD59x18 factor = (diff * diff) / (sigmaSq * sigmaSq) - convert(1) / sigmaSq;
        return factor * eval(mu, lambda, sigma, x);
    }

    /// @notice Verify the L₂ norm invariant: λ² ≈ 2·k²·σ·√π
    /// @dev Uses relative tolerance NORM_TOLERANCE (0.1%).
    function verifyNorm(SD59x18 lambda, SD59x18 sigma, SD59x18 kSquared) internal pure {
        SD59x18 lhs = lambda * lambda;
        SD59x18 rhs = convert(2) * kSquared * sigma * SQRT_PI;

        SD59x18 diff = lhs > rhs ? lhs - rhs : rhs - lhs;
        SD59x18 maxVal = lhs > rhs ? lhs : rhs;

        if (diff / maxVal > NORM_TOLERANCE) revert InvalidNorm();
    }

    /// @notice 4-check min-point verification for collateral calculation.
    /// @param fMu Current aggregate mean
    /// @param fLambda Current aggregate lambda
    /// @param fSigma Current aggregate sigma
    /// @param gMu Proposed new aggregate mean
    /// @param gLambda Proposed new aggregate lambda
    /// @param gSigma Proposed new aggregate sigma
    /// @param candidate The x-coordinate of the claimed minimum of g(x)−f(x)
    /// @return minValue The (negative) value g(candidate)−f(candidate); collateral = −minValue
    function verifyMinPoint(
        SD59x18 fMu,
        SD59x18 fLambda,
        SD59x18 fSigma,
        SD59x18 gMu,
        SD59x18 gLambda,
        SD59x18 gSigma,
        SD59x18 candidate
    ) internal pure returns (SD59x18 minValue) {
        // Check 1: Critical point — |g'(x) − f'(x)| < EPSILON
        SD59x18 gPrime = derivative(gMu, gLambda, gSigma, candidate);
        SD59x18 fPrime = derivative(fMu, fLambda, fSigma, candidate);
        SD59x18 firstDerivDiff = gPrime - fPrime;
        if (firstDerivDiff < ZERO) firstDerivDiff = -firstDerivDiff;
        if (firstDerivDiff > EPSILON) revert NotCriticalPoint();

        // Check 2: Minimum — g''(x) − f''(x) > 0
        SD59x18 gDoublePrime = secondDerivative(gMu, gLambda, gSigma, candidate);
        SD59x18 fDoublePrime = secondDerivative(fMu, fLambda, fSigma, candidate);
        if (gDoublePrime - fDoublePrime < ZERO) revert NotMinimum();

        // Check 3: Geometric side check — candidate must be on opposite side of g's mean from f's mean
        if (gMu > fMu) {
            if (candidate >= fMu) revert WrongSide();
        } else if (gMu < fMu) {
            if (candidate <= fMu) revert WrongSide();
        } else {
            // Equal means: minimum is in the tails, candidate must be at least 1σ from shared mean
            SD59x18 dist = candidate - fMu;
            if (dist < ZERO) dist = -dist;
            if (dist < fSigma) revert WrongSide();
        }

        // Value computation (for Check 4 and return value)
        SD59x18 gVal = eval(gMu, gLambda, gSigma, candidate);
        SD59x18 fVal = eval(fMu, fLambda, fSigma, candidate);
        minValue = gVal - fVal;

        // Check 4: Dust threshold — min value is meaningfully negative
        if (minValue > -DUST_THRESHOLD) revert DustPosition();
    }

    /// @notice Derive lambda from the invariant: λ = √(2·k²·σ·√π)
    function computeLambda(SD59x18 kSquared, SD59x18 sigma) internal pure returns (SD59x18) {
        SD59x18 inner = convert(2) * kSquared * sigma * SQRT_PI;
        return inner.sqrt();
    }

    /// @notice Closed-form min of g(x)−f(x) for cross-checking in tests.
    /// @dev m = λ_g/(2·σ_g·√π) − λ_f/√(2π·(σ_f²+σ_g²)) · exp(−(μ_f−μ_g)²/(2·(σ_f²+σ_g²)))
    function computeFormulaMin(
        SD59x18 fMu,
        SD59x18 fLambda,
        SD59x18 fSigma,
        SD59x18 gMu,
        SD59x18 gLambda,
        SD59x18 gSigma
    ) internal pure returns (SD59x18) {
        // Term 1: Self-norm — λ_g / (2·σ_g·√π)
        SD59x18 selfNorm = gLambda / (convert(2) * gSigma * SQRT_PI);

        // Combined sigma for the cross-term
        SD59x18 fSigmaSq = fSigma * fSigma;
        SD59x18 gSigmaSq = gSigma * gSigma;
        SD59x18 combinedSigmaSq = fSigmaSq + gSigmaSq;
        SD59x18 combinedSigma = combinedSigmaSq.sqrt();

        // Cross-term amplitude: λ_f / (√(2π) · combinedSigma)
        SD59x18 crossAmplitude = fLambda / (SQRT_TWO_PI * combinedSigma);

        // Cross-term exponent: −(μ_f − μ_g)² / (2·(σ_f² + σ_g²))
        SD59x18 muDiff = fMu - gMu;
        SD59x18 exponent = -(muDiff * muDiff) / (convert(2) * combinedSigmaSq);
        SD59x18 crossTerm = crossAmplitude * exponent.exp();

        return selfNorm - crossTerm;
    }

    /// @dev Shared exponential term: exp(−(x−μ)²/(2σ²))
    function _expTerm(SD59x18 mu, SD59x18 sigma, SD59x18 x) private pure returns (SD59x18) {
        SD59x18 diff = x - mu;
        SD59x18 exponent = -(diff * diff) / (convert(2) * sigma * sigma);
        return exponent.exp();
    }
}
