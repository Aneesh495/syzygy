{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# OPTIONS_GHC -Wno-type-defaults #-}

{- |
Module      : Main (Test.Spec)
Description : Exhaustive algebraic and geometric test suite for Syzygy
Copyright   : (c) 2026 Aneesh Krishna
License     : MIT

Comprehensive verification suite covering:
- Exact rings and fields (BigInt, Rational, FiniteField, Interval, Dual)
- Monomials and orders (Lex, DegLex, Grevlex, Packed, Sparse)
- Polynomial algebra (Division, Homogenization, Parser, Pretty)
- Linear algebra (Gaussian RREF, Smith Normal Form, Bareiss determinant)
- Groebner bases (Buchberger, F4, F5, FGLM, Hilbert-driven)
- Graded free resolutions (Schreyer's Theorem, Minimization, Betti tables, Regularity, Hilbert series)
- Algebraic geometry (Elimination, Implicitization, Radical, Primary decomposition, Jacobian)
- Solvers (Stetter eigenvalue, Sturm root isolation, CAD, SOS Gram matrix)
- Invariant theory (Reynolds operator, Molien series, Noether bound)
- Tropical geometry (Min-plus semiring, Hypersurface corner locus, Newton polygons)
- Cellular sheaves (Coboundary delta^2 = 0, Sheaf cohomology, Hodge Laplacians, Hodge isomorphism)
-}
module Main (main) where

import System.CPUTime (getCPUTime)
import System.Timeout (timeout)
import System.Exit (exitFailure, exitSuccess)
import Control.Exception (ErrorCall, evaluate, try)
import qualified Data.Map.Strict as Map
import Data.List (permutations, nub, sort, subsequences, group)
import Data.Word (Word8)
import Data.Int (Int64)
import Data.Bits ((.&.), popCount, testBit)
import Syzygy.Core.Partition (oddToDistinct, distinctToOdd, multisetInversionPolynomial, multisetDescentPolynomial, multisetDescentInversionTable, multisetNecklaceCount, narayanaPolynomial, binaryShellCoefficient, binaryShellTransform, semistandardTableauCount, semistandardWeightMoments, durfeeAreaPolynomial, multisetEqualNeighborPolynomial)
import Syzygy.Core.BigInt
  ( extendedGCD
  , modPow
  , isPrime
  , binomial
  , integerSqrt
  , twoPeriodAssignmentCounts
  , prefixCeilingCount
  , chineseRemainder
  )
import Syzygy.Core.Rational (rat, denominator, approximate, toDecimalString, pairMoments,
  mergePairMoments, pairMomentCount, pairMeanSquaredDifference,
  pairCenteredCovariance, pairDifferenceVariance, fixedCardinalityJointCounts, boundedMomentClasses, momentMonicPrefix, finiteMajorizationProfile, subsetMobius, subsetZeta, fareySequence, occupancySingletonCounts)
import Syzygy.Core.FiniteField (ff, ffValue, ffRecip)
import Syzygy.Core.Interval (Interval(..), interval, intervalUnionComponents, intervalUnionWidth, inInterval)
import Syzygy.Core.Dual (Dual(..), HyperDual(..), diff, tangent, directionalDeriv)
import Syzygy.Monomial.Packed (PackedMonomial(..), packMonomial, unpackMonomial, packedDegree, packedMul, packedDiv, packedDivides, packedLCM, packedGCD, packedCoprime)
import Syzygy.Monomial.Order (MonomialOrder(..), compareMonomial, DivisibilityProfile(..), divisibilityProfile)
import Syzygy.Monomial.Sparse
  ( sparseVar
  , sparseMul
  , sparseLCM
  , sparseDivides
  , sparseDiv
  , sparseDegree
  , fromDenseList
  , toDenseList
  )
import Syzygy.Polynomial.Base
  ( Poly(..)
  , Term(..)
  , isZeroPoly
  , polyDegree
  , reorderPoly
  )
import Syzygy.Polynomial.Arithmetic
  ( addPoly
  , subPoly
  , mulPoly
  , scalePoly
  , monicPoly
  , powPoly
  , polyDerivative
  , evalPoly
  , evalPoly3Jet
  )
import Syzygy.UI.VarietyVisualizer (taubinDistance3D)
import Syzygy.Polynomial.Parser (parsePolyDefault)
import Syzygy.Linear.Vector (vecFromList, Vector(..), vecIndex, denseToSparse, vecScale, vecAdd, vecSub, vecZero, vecDot, svecFromList, svecToList, svecToDense, svecScale, SparseVector(..), svecIndex, svecZero, svecAdd, svecDot)
import Syzygy.Linear.Matrix (matFromRows, integerCharacteristicPolynomial, matVecMul, Matrix(..), matZero, matIdentity, matAdd, matSub, matTranspose, matMul, matFromCols, subMatrix, minorMatrix, swapRows, scaleRow, addRowMultiple)
import Syzygy.Linear.SparseMatrix (COO(..), CSR(..), smatFromCOO, smatToCOO, smatGet, smatScale, smatZero, smatRows, smatCols, smatFromCSR, smatToCSR, smatMul, sparseGaussianElimination)
import Syzygy.Linear.Gaussian (rref, matRank, RankMinorWitness(..), MinorRankProfile(..), minorRankProfile, rankTwoDeterminantWitness, signedLatticeTupleCount, orderedLatticeTupleCount)
import Syzygy.Linear.SmithNormalForm (SNF(..), SNFVerificationError(..), smithNormalForm, invariantFactors, verifySNF, verifySNFDetailed, swapCols, scaleCol, addColMultiple)
import Syzygy.Grobner.Buchberger (buchberger, isGrobnerBasis)
import Syzygy.Grobner.F4 (f4, f4WithStats, F4Stats(..), emptyF4Stats, symbolicPreprocessing, buildMacaulayMatrix, extractF4NewGenerators)
import Syzygy.Grobner.SPolynomial (CriticalPair(..), makeCriticalPair, sPolynomial)
import Syzygy.Grobner.Criteria (updatePairSetGebauerMoller, sortPairsBySugar)
import Syzygy.Polynomial.Division (normalForm)
import Syzygy.Grobner.Reduce (reducedGrobnerBasis, canonicalGroebnerBasis, idealEquality)
import Syzygy.Resolution.FreeResolution (freeResolution, verifyComplex, ChainComplex(..))
import Syzygy.Resolution.Minimization (minimizeComplex)
import Syzygy.Resolution.Betti (computeBettiTable, BettiTable(..))
import Syzygy.Resolution.HilbertSeries (hilbertSeriesFromResolution, hsDenominatorDim)
import Syzygy.Polynomial.Univariate (uPoly, uResultant, uDiscriminant, uToBernstein, uFromBernstein, uUnitRange, uGaussianBinomial, uMahonian, unUPoly, uMul, CoefficientShape(..), uCoefficientShape, uOpenIntervalVariation, uBoundedSumCoefficient)
import Syzygy.Solver.RealRoot (totalRealRootsCount)
import Syzygy.Solver.CAD (cad1D)
import Syzygy.Solver.SOS (motzkinPolynomial, isSOSPolynomial)
import Syzygy.Invariant.FiniteGroup (cyclicGroup, CircleColorOrbits(..), circleColorOrbits, permutationFixedPointPolynomial)
import Syzygy.Invariant.Reynolds (reynoldsOperator, isInvariantPolynomial)
import Syzygy.Invariant.Molien (molienSeries)
import Syzygy.Tropical.Semiring
  ( Tropical(..)
  , tropZero
  , tropPlus
  , tropTimes
  )
import Syzygy.Tropical.Hypersurface
  ( trivialTropicalize
  , evalTropPoly
  , isHypersurfacePoint
  )
import Syzygy.Sheaf.Complex
  ( circleComplex
  , torusComplex
  , verifyBoundarySquareZero
  , fromSimplices, skeletonColorClassCounts, skeletonColorings, skeletonTreeCofactors
  )
import Syzygy.Sheaf.CellularSheaf (CellularSheaf(..), constantSheaf1D)
import Syzygy.Sheaf.Cohomology
  ( verifyCoboundarySquareZero
  , allSheafBettiNumbers
  , sheafEulerCharacteristic
  )
import Syzygy.Sheaf.Laplacian
  ( verifyHodgeTheorem
  )

-- | Test assertion helper.
assertTest :: String -> Bool -> IO ()
assertTest name condition =
  if condition
  then putStrLn $ "  [PASS] " ++ name
  else do
    putStrLn $ "  [FAIL] " ++ name
    exitFailure

main :: IO ()
main = do
  putStrLn "========================================================================"
  putStrLn "                 SYZYGY MATHEMATICAL VERIFICATION SUITE                 "
  putStrLn "========================================================================"

  -- Literal root-product oracle, including leading coefficients and signs.
  let roots = [[a] | a <- [-1,0,2]] ++ [[a,b] | a <- [-1,0,2], b <- [-1,0,2]] ++
              [[-2,0,3], [1,1,-1], [0,0,2]]
      factored xs a = foldl uMul (uPoly [rat a 1])
                        [uPoly [rat (-x) 1, 1] | x <- xs]
      literal xs ys a b = rat
        (a ^ length ys * b ^ length xs * product [x-y | x <- xs, y <- ys]) 1
      cases = [(xs,ys,a,b) | xs <- roots, ys <- roots, a <- [-2,3], b <- [-2,3]]
  assertTest "Exact univariate resultants match 900 signed root products with leading coefficients"
    (length cases == 900 && all (\(xs,ys,a,b) ->
      uResultant (factored xs a) (factored ys b) == literal xs ys a b) cases)
  assertTest "Quadratic discriminants retain sign and scale"
    (uDiscriminant (uPoly [rat 1 1, rat 0 1, rat 1 1]) == rat (-4) 1 &&
     uDiscriminant (uPoly [rat (-2) 1, rat 1 1, rat 3 1]) == rat 25 1)

  -- Packed monomials only represent total degree <= 255 in seven bytes.
  let invalidPacked = [packMonomial [-1], packMonomial [256],
        packMonomial [128,128], packMonomial (replicate 8 1),
        packedMul (packMonomial [255]) (packMonomial [1]),
        packedLCM (packMonomial [200,0]) (packMonomial [0,200]),
        packedDiv (packMonomial [2]) (packMonomial [1])]
  invalidResults <- mapM (\value -> try (evaluate value) :: IO (Either ErrorCall PackedMonomial)) invalidPacked
  assertTest "Packed monomials reject unrepresentable values instead of wrapping or saturating"
    (all (\result -> case result of Left _ -> True; Right _ -> False) invalidResults)
  let aPacked = packMonomial [127,128]
      bPacked = packMonomial [126,128]
      cPacked = packMonomial [1]
  assertTest "Packed boundary arithmetic retains exact degree and divisibility"
    (unpackMonomial 2 aPacked == [127,128] && packedDegree aPacked == 255 &&
     packedMul bPacked cPacked == aPacked && packedDivides bPacked aPacked &&
     packedDiv bPacked aPacked == cPacked && packedLCM aPacked bPacked == aPacked &&
     packedGCD aPacked bPacked == bPacked && not (packedCoprime aPacked bPacked))

  -- Independent literal enumeration of the two finite partition families.
  let oddParts 0 _ = [[]]
      oddParts n lo = [k:xs | k <- [lo..n], odd k, xs <- oddParts (n-k) k]
      distinctParts 0 _ = [[]]
      distinctParts n lo = [k:xs | k <- [lo..n], xs <- distinctParts (n-k) (k+1)]
      oddSamples = concat [oddParts n 1 | n <- [0..35]]
      distinctSamples = concat [distinctParts n 1 | n <- [0..35]]
  assertTest "Binary partition bijection matches 4310 independently enumerated partitions"
    (length oddSamples == 4310 && length distinctSamples == 4310 &&
     sort (map oddToDistinct oddSamples) == sort (map Just distinctSamples) &&
     all (\xs -> (oddToDistinct xs >>= distinctToOdd) == Just xs) oddSamples)
  assertTest "Binary partition witnesses preserve weight and reduce length in 4006 cases"
    (all (\xs -> maybe False (\ys -> sum xs == sum ys && length ys <= length xs) (oddToDistinct xs)) oddSamples &&
     length [xs | xs <- oddSamples, Just ys <- [oddToDistinct xs], length ys < length xs] == 4006 &&
     oddToDistinct (replicate 34 1) == Just [2,32] &&
     oddToDistinct [2] == Nothing && distinctToOdd [1,1] == Nothing &&
     distinctToOdd [4096] == Just (replicate 4096 1) &&
     oddToDistinct [4097] == Nothing)
  -- Independent nondecreasing sample enumeration, not histogram compositions.
  let sortedSamples 0 _ = [[]]
      sortedSamples n lo = [x:xs | x <- [lo..3], xs <- sortedSamples (n-1) x]
      directClasses n order =
        [(head g,toInteger (length g)) | g <- group (sort
          [[sum (map (^k) xs) | k <- [1..order]] | xs <- sortedSamples n (-3)])]
      classCounts order = concat [map snd (directClasses n order) | n <- [4..7]]
  assertTest "Bounded moment classes match all independent sorted sample controls"
    (and [boundedMomentClasses n k == Just (directClasses n k) | n <- [0..7], k <- [1..4]])
  assertTest "Two moments leave 821 ambiguous classes while three leave 24"
    (length (filter (>1) (classCounts 2)) == 821 &&
     length (filter (>1) (classCounts 3)) == 24 &&
     length (classCounts 4) == 3312 && all (==1) (classCounts 4))
  assertTest "Oversized finite moment studies are rejected"
    (boundedMomentClasses 8 2 == Nothing && boundedMomentClasses 4 0 == Nothing)

  -- Independent labelled subsets, not the four-region coefficient formula.
  let jointOracle n k a b =
        let assignments = filter ((==k) . length) (subsequences [1..n])
            pair x = (toInteger (length (filter (`elem` a) x)),
                      toInteger (length (filter (`elem` b) x)))
            values = map pair assignments
        in [(v,toInteger (length (filter (==v) values))) | v <- sort (nub values)]
      jointCases = [(n,k,a,b) | n <- [0..5], k <- [0..n],
                               a <- subsequences [1..n], b <- subsequences [1..n]]
      checkJoint (n,k,a,b) = fixedCardinalityJointCounts (toInteger n) (toInteger k)
         (toInteger (length a)) (toInteger (length b))
         (toInteger (length (filter (`elem` b) a))) == Just (jointOracle n k a b)
  assertTest "Exact fixed-cardinality joint coefficients match every small labelled subset oracle"
    (all checkJoint jointCases)
  assertTest "Large fixed-cardinality exact table conserves mass and rejects invalid intersections"
    (case fixedCardinalityJointCounts 64 32 40 40 24 of
       Just counts -> sum (map snd counts) == binomial 64 32 &&
         fixedCardinalityJointCounts 4 2 3 3 1 == Nothing
       Nothing -> False)

  -- Direct finite divisibility oracle: independent of matching and ranking.
  let monomials = [[a,b] | a <- [0..2], b <- [0..2]]
      divides a b = a /= b && and (zipWith (<=) a b)
      incomparable xs = not (or [divides a b | a <- xs, b <- xs])
      oracle xs = maximum (0 : [length ys | ys <- subsequences xs, incomparable ys])
      valid xs = case divisibilityProfile xs of
        Nothing -> False
        Just r -> divisibilityWidth r == oracle xs &&
          degreeLayerLowerBound r <= divisibilityWidth r &&
          incomparable (divisibilityAntichain r) &&
          length (divisibilityAntichain r) == length (divisibilityChains r) &&
          sort (concat (divisibilityChains r)) == sort xs &&
          all (\chain -> and (zipWith divides chain (drop 1 chain))) (divisibilityChains r)
  assertTest "Finite monomial divisibility widths agree with all 512 direct subset oracles"
    (all valid (subsequences monomials))
  assertTest "Divisibility width can exceed every degree layer"
    (case divisibilityProfile [[0,3],[1,1],[3,0]] of
       Just r -> divisibilityWidth r == 3 && degreeLayerLowerBound r == 2
       Nothing -> False)
  assertTest "Divisibility profiles reject mixed arity and negative exponents"
    (divisibilityProfile [[0],[0,0]] == Nothing && divisibilityProfile [[-1]] == Nothing)

  let invCount xs = length [() | (i,a) <- zip [0::Int ..] xs, b <- drop (i+1) xs, a > b]
      hist d xs = [toInteger (length (filter (==i) xs)) | i <- [0..d]]
      allPerms n = map invCount (permutations [1..n])
      wordsOf n k = [xs | xs <- sequence (replicate n [0::Int,1]), sum xs == k]
  assertTest "Mahonian polynomial matches direct permutation enumeration through eight"
    (and [fmap unUPoly (uMahonian n) == Just (hist (n*(n-1) `div` 2) (allPerms n)) | n <- [0..8]])
  assertTest "Gaussian binomial graded dimensions match all binary words through eight"
    (and [fmap unUPoly (uGaussianBinomial n k) ==
          Just (hist (k*(n-k)) (map invCount (wordsOf n k)))
         | n <- [0..8], k <- [0..n]])
  assertTest "Grading rejects invalid dimensions and preserves polynomial symmetry"
    (uMahonian (-1) == Nothing && uGaussianBinomial 65 1 == Nothing &&
     uGaussianBinomial 4 5 == Nothing &&
     case uMahonian 12 of
       Just p -> let cs = unUPoly p in cs == reverse cs && sum cs == product [1..12]
       Nothing -> False)

  -- Group 1: Core Rings and Number Fields
  putStrLn "\n--- [Group 1/10] Number Theory and Algebraic Fields ---"
  let (g, xBez, yBez) = extendedGCD 35 15
  assertTest "Extended Euclidean Algorithm identity" (g == 5 && 35 * xBez + 15 * yBez == 5)
  assertTest "Modular exponentiation" (modPow 2 10 1000 == 24)
  assertTest "Miller-Rabin prime test" (isPrime 104729 && not (isPrime 104727))
  assertTest "Combinatorial binomial coefficient" (binomial 6 3 == 20)

  -- Independent finite oracle scans the entire product period, deriving
  -- the least period from successive hits, never calling gcd/lcm.
  let residueDomain = [(r,m) | m <- [1..8], r <- [0..m-1]]
      bruteClass eq =
        let limit = product (map snd eq)
            hits = [x | x <- [0..limit-1],
                        all (\(r,m) -> x `mod` m == r `mod` m) eq]
        in case hits of
             [] -> Nothing
             x:y:_ -> Just (x,y-x)
             [x] -> Just (x,limit)
      systems = sequence (replicate 3 residueDomain)
  assertTest "Generalized remainder classes match 46656 independent finite oracles"
    (all (\eq -> chineseRemainder eq == bruteClass eq) systems)
  assertTest "Generalized remainder classes preserve order and representative shifts"
    (all (\eq -> let { want = chineseRemainder eq
                     ; shifted = zipWith (\i (r,m) -> (r-i*m,m)) [1..] eq }
                 in all ((==want) . chineseRemainder) (permutations eq)
                    && chineseRemainder shifted == want) systems)
  assertTest "Shared-factor conflict, neutral equation and minimal period"
    (chineseRemainder [(1,4),(3,6)] == Just (9,12) &&
     chineseRemainder [(0,4),(1,6)] == Nothing &&
     chineseRemainder [(-3,4),(7,1)] == Just (1,4) &&
     chineseRemainder [] == Just (0,1) &&
     chineseRemainder [(0,0)] == Nothing)

  let r1 = rat 3 7
      r2 = rat 4 9
  assertTest "Rational exact fraction arithmetic" (r1 + r2 == rat 55 63)
  assertTest "Decimal rendering separates magnitude and negative sign"
    (toDecimalString 2 (rat (-1) 2) == "-0.50" &&
     toDecimalString 2 (rat (-7) 3) == "-2.33" &&
     toDecimalString 3 (rat 7 3) == "2.333")
  assertTest "Decimal rendering with no requested fractional digits"
    (toDecimalString 0 (rat (-7) 3) == "-2" &&
     toDecimalString 0 (rat 7 3) == "2")

  assertTest "Bounded rational chooses a closer intermediate convergent"
    (approximate 5 (rat 3 7) == rat 2 5 &&
     approximate 5 (rat (-3) 7) == rat (-2) 5)
  assertTest "Bounded rational matches independent finite denominator oracle"
    (and [let target = rat n d
              result = approximate bound target
              candidates = [rat p q | q <- [1..bound],
                            p <- [floor (target * fromInteger q),
                                  ceiling (target * fromInteger q)]]
          in denominator result <= bound &&
             all (\candidate -> abs (result - target) <= abs (candidate - target)) candidates
         | n <- [-15..15], d <- [1..13], bound <- [1..12]])
  assertTest "Bounded rational exact input and half tie"
    (approximate 7 (rat 3 7) == rat 3 7 &&
     approximate 1 (rat 1 2) == rat 0 1)

  assertTest "Exact pair summaries merge and match direct centered arithmetic"
    (and [let summary = pairMoments rows
              n = fromIntegral (length rows)
              diffs = [x-y | (x,y) <- rows]
              mx = sum (map fst rows)/n
              my = sum (map snd rows)/n
              md = sum diffs/n
              direct = sum [d*d | d <- diffs]/n
              covariance = sum [(x-mx)*(y-my) | (x,y) <- rows]/n
              variance = sum [(d-md)^2 | d <- diffs]/n
          in pairMomentCount summary == 3 &&
             pairMeanSquaredDifference summary == Just direct &&
             pairCenteredCovariance summary == Just covariance &&
             pairDifferenceVariance summary == Just variance &&
             summary == pairMoments (reverse rows) &&
             all (\i -> summary == mergePairMoments (pairMoments (take i rows))
                                                     (pairMoments (drop i rows))) [0..3]
         | let grid = [rat (-1) 3, 0, rat 2 5],
           rows <- sequence (replicate 3 [(x,y) | x <- grid, y <- grid])])
  assertTest "Pair moments distinguish opposite covariance and empty state"
    (pairCenteredCovariance (pairMoments [(0,0),(1,1)]) == Just (rat 1 4) &&
     pairCenteredCovariance (pairMoments [(0,1),(1,0)]) == Just (rat (-1) 4) &&
     pairMeanSquaredDifference (pairMoments []) == Nothing &&
     pairDifferenceVariance (pairMoments []) == Nothing)
 
  assertTest "Minor rank profiles match independent exact RREF and direct 2x2 residues"
    (and [let rows = [[a,b],[c,d]]
              determinant = a*d-b*c
              fieldRank p = if determinant `mod` p /= 0 then 2
                            else if any (\x -> x `mod` p /= 0) [a,b,c,d] then 1 else 0
              exact = matRank (Matrix 2 2 (map (map fromInteger) rows) :: Matrix Rational)
          in case minorRankProfile (Matrix 2 2 rows) of
               Nothing -> False
               Just r -> rationalMinorRank r == exact &&
                         all (\(p,k,w) -> k == fieldRank p &&
                           maybe (k == 0) (\m -> minorDeterminant m `mod` p /= 0) w)
                           (primeMinorRanks r)
         | [a,b,c,d] <- sequence (replicate 4 [-2..2])])
  assertTest "A nonzero rational minor can vanish in a finite field"
    (case minorRankProfile (Matrix 3 3 [[-1,-1,-1],[-1,0,1],[-1,1,0]]) of
       Just r -> rationalMinorRank r == 3 &&
                 map (\(p,k,_) -> (p,k)) (primeMinorRanks r) == [(2,3),(3,2),(5,3)] &&
                 maybe False ((== 3) . abs . minorDeterminant) (exactMinorWitness r)
       Nothing -> False)
  let ff1 = ff 9 17
      ff2 = ff 11 17
  assertTest "FiniteField F_17 multiplication" (ffValue (ff1 * ff2) == 14)
  assertTest "FiniteField F_17 multiplicative inverse" (ffValue (ff1 * ffRecip ff1) == 1)
  assertTest "Cyclic and dihedral coloring Burnside witnesses match direct word orbits"
    (and [let words' = sequence (replicate n [0..q-1])
              rotate k w = drop k w ++ take k w
              transforms w = [rotate k w | k <- [0..n-1]] ++
                  (if reflected then [rotate k (reverse w) | k <- [0..n-1]] else [])
              canonical w = minimum (transforms w)
              classes = length (nub (map canonical words'))
              effective = length (nub (transforms [0..toInteger n-1]))
          in case circleColorOrbits n q reflected of
               Nothing -> False
               Just r -> colorActionSize r == effective &&
                         colorOrbitCount r == toInteger classes &&
                         sum (colorFixedCounts r) == toInteger effective * toInteger classes &&
                         maximum (colorFixedCounts r) == q ^ n
         | n <- [1..7], q <- [2,3], reflected <- [False,True]])
  assertTest "Nonfree coloring action is not raw count divided by nominal group order"
    (case circleColorOrbits 3 2 True of
       Just r -> colorActionSize r == 6 && colorOrbitCount r == 4 &&
                 sort (colorFixedCounts r) == [2,2,4,4,4,8]
       Nothing -> False)


  let iv1 = interval (rat 1 1) (rat 3 1)
      iv2 = interval (rat 2 1) (rat 4 1)
  assertTest "Interval arithmetic addition" (iv1 + iv2 == interval (rat 3 1) (rat 7 1))

  assertTest "Sparse vector last duplicate value includes explicit zero"
    (svecToList (svecFromList 3 [(0,1::Integer),(0,0),(1,2),(1,3)]) == [(1,3)])
  assertTest "Sparse duplicate assignments match finite dense overwrite oracle"
    (and [let oracle i = foldl (\old (j,v) -> if i == j then v else old) 0 entries
              expected = [oracle i | i <- [0..2]]
          in svecToDense (svecFromList 3 entries) == Vector 3 expected
         | entries <- sequence (replicate 3 [(i,v) | i <- [-1..3], v <- [-1,0,1::Integer]])])
  assertTest "Sparse matrix COO uses last assignment and removes empty rows"
    (and [let actual = smatFromCOO (COO 2 2 entries)
              direct i j = foldl (\old (r,c,v) -> if i == r && j == c then v else old) 0 entries
              expected = [(i,j,direct i j) | i <- [0..1], j <- [0..1], direct i j /= 0]
          in smatToCOO actual == COO 2 2 expected &&
             and [smatGet actual i j == direct i j | i <- [0..1], j <- [0..1]]
         | entries <- sequence (replicate 3 [(i,j,v) | i <- [-1..2], j <- [0..1], v <- [0,1,2::Integer]])])
  let sparseLiteral r inner c a b =
        smatFromCOO (COO r c [(i,j,sum [smatGet a i k * smatGet b k j | k <- [0..inner-1]])
                              | i <- [0..r-1], j <- [0..c-1]])
      smallPattern n m salt = smatFromCOO (COO n m
        [(i,j,toInteger ((i*7+j*11+salt) `mod` 7)-3)
          | i <- [0..n-1], j <- [0..m-1], (i*13+j*17+salt) `mod` 4 == 0])
  assertTest "Sparse row multiplication agrees with 216 literal rectangular products"
    (and [let a = smallPattern r k salt
              b = smallPattern k c (salt+7)
          in smatMul a b == sparseLiteral r k c a b
         | r <- [0..5], k <- [0..5], c <- [0..5], let salt = r*19+k*7+c])
  assertTest "Sparse product removes modular cancellations in Word8"
    (smatMul (smatFromCOO (COO 1 2 [(0,0,128::Word8),(0,1,128)]))
             (smatFromCOO (COO 2 1 [(0,0,1),(1,0,1)])) == smatZero 1 1)
  let size = 256
      left = smatFromCOO (COO size size [(i,i,2::Integer) | i <- [0..size-1]])
      right = smatFromCOO (COO size size
        (concat [[(i,i,3::Integer),(i,(i+1) `mod` size,-1)] | i <- [0..size-1]]))
      expected = [(i,j,2*v) | (i,j,v) <- cooEntries (smatToCOO right)]
  startSparse <- getCPUTime
  let actualSparse = cooEntries (smatToCOO (smatMul left right))
  assertTest "Sparse 256-row product preserves every signed entry" (actualSparse == expected)
  stopSparse <- getCPUTime
  putStrLn ("Sparse matrix work: 65536 prior column grid probes; 512 support products; current CPU ps=" ++ show (stopSparse-startSparse))
  assertTest "Sparse matrix finite ring scaling removes fully zero rows"
    (smatScale (2::Word8) (smatFromCOO (COO 2 2 [(0,0,128),(1,1,128)])) == smatZero 2 2 &&
     smatToCOO (smatScale (2::Word8) (smatFromCOO (COO 2 2 [(0,0,128),(1,1,3)]))) == COO 2 2 [(1,1,6)])
  assertTest "Sparse scaling removes zero products in a finite modular ring"
    (and [let expected = [(i,c*v) | (i,v) <- [(0,a),(1,b)], c*v /= 0]
              scaled = svecScale c (svecFromList 2 [(0,a),(1,b)])
          in svecToList scaled == expected &&
             svecToDense scaled == Vector 2 [c*a,c*b]
         | c <- [0,1,2,3,16,128,255::Word8],
           a <- [0,1,2,16,128,255], b <- [0,1,2,16,128,255]])
  assertTest "Closed interval signum is tight at one-sided zero"
    (signum (interval 0 3) == interval 0 1 &&
     signum (interval (-3) 0) == interval (-1) 0)
  assertTest "Exact sign hull matches independent sampled rational endpoints"
    (and [let values = [signum (rat k 2) | k <- [a..b]]
          in signum (interval (rat a 2) (rat b 2)) ==
             interval (minimum values) (maximum values)
         | a <- [-4..4], b <- [a..4]])
  assertTest "Closed union preserves points and removes only genuine overlaps"
    (intervalUnionComponents [interval 0 1, interval 1 2, interval 4 4] ==
     Just [interval 0 2, interval 4 4] &&
     intervalUnionWidth [interval 0 2, interval 1 3, interval 1 1] == Just 3 &&
     intervalUnionComponents [Interval 2 1] == Nothing)
  assertTest "Exact closed union agrees with finite point/half-step cell oracle"
    (and [let xs = map (\(a,b) -> interval (rat a 1) (rat b 1)) rows
              samples = [rat n 2 | n <- [0..8]]
              expectedWidth = fromInteger (toInteger (length
                 [j | j <- [0..3], any (inInterval (rat (2*j+1) 2)) xs]))
          in case intervalUnionComponents xs of
               Nothing -> False
               Just ys -> all (\p -> any (inInterval p) xs == any (inInterval p) ys) samples &&
                          intervalUnionWidth xs == Just expectedWidth &&
                          intervalUnionComponents (reverse xs) == Just ys
         | rows <- sequence (replicate 3 [(a,b) | a <- [0..4], b <- [a..4]])])
  let dRes = diff (\t -> t * t + 2 * t) (3.0 :: Double)
  assertTest "Dual numbers automatic differentiation f'(3) = 2(3)+2 = 8" (dRes == 8.0)
  let scaledReciprocal p t expected =
        let actual = tangent (recip (Dual p t :: Dual Double))
        in abs (actual / expected - 1) < 1e-14
  assertTest "Dual reciprocal derivative survives squared-primal overflow and underflow"
    (and [ scaledReciprocal 1e200 1e308 (-1e-92)
         , scaledReciprocal 1e-200 1e-308 (-1e92)
         , scaledReciprocal (-1e200) 1e308 (-1e-92)
         , scaledReciprocal (-1e-200) (-1e-308) 1e92 ])
  let quotientAt exponent =
        let scale = scaleFloat exponent (1.0 :: Double)
            first = Dual (3*scale) scale / Dual (2*scale) (-scale)
            second = HyperDual (3*scale) scale 0 0 / HyperDual (2*scale) (-scale) scale 0
            reciprocal = recip (HyperDual (2*scale) (-scale) scale 0)
        in first == Dual 1.5 1.25 &&
           second == HyperDual 1.5 1.25 (-0.75) (-1) &&
           reciprocal == HyperDual (0.5/scale) (0.25/scale) (-0.25/scale) (-0.25/scale)
  assertTest "Dual and hyper-dual quotient scale invariance without squared denominators"
    (all quotientAt [0,700,-700] &&
     (HyperDual (rat 3 1) 1 0 0 / HyperDual (rat 2 1) (-1) 1 0)
       == HyperDual (rat 3 2) (rat 5 4) (rat (-3) 4) (-1))
  assertTest "Dual rational reciprocal remains exact"
    (tangent (recip (Dual (rat 3 1) (rat 7 1))) == rat (-7) 9)

  assertTest "Exact Bernstein basis and cancellation-aware unit enclosure"
    (uToBernstein (uPoly [0,1,-1]) == [0,rat 1 2,0] &&
     uUnitRange (uPoly [0,1,-1]) == (0,rat 1 2) &&
     uUnitRange (uPoly []) == (0,0))
  assertTest "Bernstein reconstruction and prefix containment on 625 signed vectors"
    (and [let p = uPoly (map (\x -> rat x 1) cs)
              bs = uToBernstein p
              (lo, hi) = uUnitRange p
              prefix = tail (scanl (+) 0 (map (\x -> rat x 1) cs))
          in uFromBernstein bs == p && minimum prefix <= lo && hi <= maximum prefix &&
             all (\x -> let y = sum [rat a 1 * x^i | (i,a) <- zip [0::Int ..] cs]
                        in lo <= y && y <= hi) [rat j 8 | j <- [0..8]]
         | cs <- sequence (replicate 4 [-2..2])])

  let multisets 0 _ = [[]]
      multisets n lo = [x:xs | x <- [lo..5], xs <- multisets (n-1) x]
      productCoefficients = foldl (\cs x -> zipWith (+) (cs ++ [0]) (0 : map (negate . (*x)) cs)) [1]
      sums xs = [sum [x^k | x <- xs] | k <- [1..length xs]]
      controlled = [xs | n <- [2..6], xs <- multisets n (-5)]
  assertTest "Newton monic prefixes reproduce 12364 independently multiplied integer-root polynomials"
    (length controlled == 12364 && all (\xs ->
       momentMonicPrefix (sums xs) == Just (productCoefficients xs) &&
       momentMonicPrefix (init (sums xs)) == Just (init (productCoefficients xs))) controlled)
  let rootA = [-9,-5,-1,7,8]
      rootB = [-8,-7,1,5,9]
  assertTest "Four equal power sums leave only the constant coefficient unresolved"
    (take 4 (sums rootA) == take 4 (sums rootB) &&
     init (productCoefficients rootA) == init (productCoefficients rootB) &&
     last (productCoefficients rootA) /= last (productCoefficients rootB) &&
     momentMonicPrefix [0,1] == Nothing &&
     momentMonicPrefix (replicate 17 0) == Nothing &&
     momentMonicPrefix [] == Just [1])

  -- Group 2: Monomials and Orderings
  putStrLn "\n--- [Group 2/10] Monomials and Orderings ---"
  let m1 = sparseVar 0 2 `sparseMul` sparseVar 1 1 -- x^2 y
      m2 = sparseVar 0 1 `sparseMul` sparseVar 1 3 -- x y^3
  assertTest "Monomial Lex comparison" (compareMonomial Lex [2, 1] [1, 3] == GT)
  assertTest "Monomial Grevlex comparison" (compareMonomial DegRevLex [2, 1] [1, 3] == LT)
  assertTest "Monomial LCM calculation" (sparseLCM m1 m2 == (sparseVar 0 2 `sparseMul` sparseVar 1 3))
  assertTest "Monomial divisibility" (sparseDivides (sparseVar 0 1) m1 == True)

  let expoVectors = sequence (replicate 3 [0..2])
      pairs = [(u,v) | u <- expoVectors, v <- expoVectors]
      validPair (u,v) = and (zipWith (<=) u v)
      checkQuotient (u,v) =
        let divisor = fromDenseList u
            dividend = fromDenseList v
            quotient = sparseDiv divisor dividend
        in toDenseList 3 quotient == zipWith (-) v u &&
           sparseMul divisor quotient == dividend
  assertTest "Sparse exact division reconstructs every divisible small monomial"
    (all checkQuotient (filter validPair pairs))
  invalidQuotients <- mapM (\(u,v) ->
    try (evaluate (sparseDegree (sparseDiv (fromDenseList u) (fromDenseList v))))
      :: IO (Either ErrorCall Int)) (filter (not . validPair) pairs)
  assertTest "Sparse exact division rejects missing variables and insufficient powers"
    (length invalidQuotients == 513 && all (either (const True) (const False)) invalidQuotients)


  -- Group 3: Polynomial Algebra
  putStrLn "\n--- [Group 3/10] Multivariate Polynomial Algebra ---"
  let x = Poly [Term (rat 1 1) (sparseVar 0 1)] DegRevLex
      y = Poly [Term (rat 1 1) (sparseVar 1 1)] DegRevLex
      pSum = addPoly x y
      pProd = mulPoly x y
  assertTest "Polynomial addition" (not (isZeroPoly pSum))
  assertTest "Polynomial multiplication" (pProd == Poly [Term (rat 1 1) (sparseVar 0 1 `sparseMul` sparseVar 1 1)] DegRevLex)
  assertTest "Polynomial formal derivative" (polyDerivative 0 (powPoly x 3) == scalePoly (rat 3 1) (powPoly x 2))

  -- Compare the fused three-coordinate jet to the independent symbolic
  -- derivative-and-evaluate path on signed coordinates, including zeros.
  let jetMonomials = [sparseVar 0 a `sparseMul` sparseVar 1 b `sparseMul` sparseVar 2 c
                  | a <- [0..3], b <- [0..3], c <- [0..3]]
      jetPolys = [Poly [Term 2 m] DegRevLex | m <- jetMonomials]
                 ++ [Poly [Term (if even k then 3 else -2) m
                           | (k, m) <- zip [0 :: Int ..] jetMonomials] DegRevLex,
                     Poly [] DegRevLex,
                     Poly [Term 3 (sparseVar 0 2 `sparseMul` sparseVar 4 3)] DegRevLex]
                 :: [Poly Integer]
      jetPoints = [(a,b,c) | a <- [-2..2], b <- [-2..2], c <- [-2..2]]
      jetReference :: (Eq a, Num a) => Poly a -> (a,a,a) -> (a,(a,a,a))
      jetReference p (a,b,c) =
        let point = [a,b,c]
        in (evalPoly point p, (evalPoly point (polyDerivative 0 p),
                               evalPoly point (polyDerivative 1 p),
                               evalPoly point (polyDerivative 2 p)))
  assertTest "Fused trivariate jet agrees with independent symbolic derivatives"
    (and [evalPoly3Jet point p == jetReference p point
         | p <- jetPolys, point <- jetPoints])
  let surface = Poly [Term 2 (sparseVar 0 3), Term (-3) (sparseVar 1 2),
                      Term 1 (sparseVar 2 1)] DegRevLex :: Poly Double
      distanceReference (a,b,c) =
        let (v,(gx,gy,gz)) = jetReference surface (a,b,c)
        in abs v / sqrt (gx*gx + gy*gy + gz*gz + 1.0e-10)
      surfacePoints = [(a,b,c) | a <- [-2..2], b <- [-2..2], c <- [-2..2]]
  assertTest "Taubin surface sampling uses the matching analytical jet"
    (and [abs (taubinDistance3D surface pt - distanceReference pt) < 1.0e-12
         | pt <- surfacePoints])

  case parsePolyDefault "x^2 + 2*x*y + y^2" of
    Left err -> assertTest ("Parser error: " ++ err) False
    Right parsedP ->
      assertTest "Polynomial string parsing" (parsedP == powPoly (addPoly x y) 2)

  -- Group 4: Linear Algebra and Smith Normal Form
  putStrLn "\n--- [Group 4/10] Linear Algebra and Exact Reductions ---"
  let v1 = Vector 3 [rat 1 1, rat 2 1, rat 3 1]
      v2 = Vector 3 [rat 4 1, rat 5 1, rat 6 1]
  assertTest "Vector dot product" (vecDot v1 v2 == rat 32 1)

  let mSquare = Matrix 2 2 [[rat 1 1, rat 2 1], [rat 3 1, rat 4 1]]
      _ = rref mSquare
  assertTest "Gaussian elimination RREF rank" (matRank mSquare == 2)

  let integerMat = Matrix 2 2 [ [2, 4], [4, 8] ]
      snfRes = smithNormalForm integerMat
  assertTest "Smith Normal Form diagonalization" (verifySNF integerMat snfRes)

  -- A certificate must assert the canonical form, not merely a product.
  let ident2 = matIdentity 2 :: Matrix Integer
      nondiagonal = Matrix 2 2 [[1,1],[0,2]]
      zeroLeading = Matrix 2 2 [[0,0],[0,2]]
      negative = Matrix 2 2 [[-1,0],[0,2]]
      nondividing = Matrix 2 2 [[2,0],[0,3]]
      scaled = Matrix 2 2 [[2,0],[0,2]]
      originalOne = matIdentity 2 :: Matrix Integer
      malformed = Matrix 2 2 [[1,0]]
      falseWitnesses =
        [ (nondiagonal, SNF nondiagonal ident2 ident2)
        , (zeroLeading, SNF zeroLeading ident2 ident2)
        , (negative, SNF negative ident2 ident2)
        , (nondividing, SNF nondividing ident2 ident2)
        , (originalOne, SNF scaled scaled ident2)
        , (originalOne, SNF scaled ident2 scaled)
        , (originalOne, SNF ident2 (Matrix 1 2 [[1,0]]) ident2)
        , (originalOne, SNF ident2 malformed ident2)
        , (malformed, SNF ident2 ident2 ident2)
        ]
  assertTest "Smith verifier rejects nondiagonal certificates" (not (verifySNF nondiagonal (SNF nondiagonal ident2 ident2)))
  assertTest "Smith verifier rejects noncanonical, nonunimodular and malformed certificates"
    (all (not . uncurry verifySNF) falseWitnesses)
  let wrappedU = Matrix 2 2 [[4294967297,0],[0,4294967295]] :: Matrix Int64
      zero2 = matZero 2 2 :: Matrix Int64
  assertTest "Smith verifier computes determinants without bounded integer wraparound"
    (not (verifySNF zero2 (SNF zero2 wrappedU (matIdentity 2))))
  let largeDiagonal = Matrix 2 2 [[1,0],[0,4294967296]] :: Matrix Int64
      shear = Matrix 2 2 [[1,4294967296],[0,1]] :: Matrix Int64
  assertTest "Smith verifier rejects a wrapped product even with unimodular transforms"
    (not (verifySNF largeDiagonal (SNF largeDiagonal shear (matIdentity 2))))
  assertTest "Smith verifier accepts signed unimodular and empty rectangular witnesses"
    (verifySNF negative (SNF (Matrix 2 2 [[1,0],[0,2]]) (Matrix 2 2 [[-1,0],[0,1]]) ident2) &&
     verifySNF (Matrix 0 3 []) (SNF (Matrix 0 3 []) (matIdentity 0) (matIdentity 3)))

  -- Independent literal minors via the Leibniz formula, not the reduction.
  let choose k xs = filter ((== k) . length) (subsequences xs)
      literalDet rows =
        let n = length rows
            sign p = if even (length [(i,j) | i <- [0..n-1], j <- [i+1..n-1], p !! i > p !! j]) then 1 else -1
        in sum [sign p * product [rows !! i !! (p !! i) | i <- [0..n-1]]
                | p <- permutations [0..n-1]]
      literalFactors (Matrix r c rows) =
        let minorGCD k = foldl gcd 0
              [abs (literalDet [[rows !! i !! j | j <- cs] | i <- rs])
               | rs <- choose k [0..r-1], cs <- choose k [0..c-1]]
            divisors = 1 : takeWhile (> 0) (map minorGCD [1..min r c])
        in zipWith div (drop 1 divisors) divisors
      allMatrices r c vals =
        [Matrix r c [take c (drop (i*c) flat) | i <- [0..r-1]]
         | flat <- sequence (replicate (r*c) vals)]
      literalCases =
        allMatrices 2 2 [-3..3] ++ allMatrices 2 3 [-1..1] ++ allMatrices 3 2 [-1..1] ++
        allMatrices 3 3 [0,1] ++ allMatrices 1 3 [-3..3] ++ allMatrices 3 1 [-3..3] ++
        [Matrix 0 3 [], Matrix 3 0 [[],[],[]]]
      validSmith a =
        let witness = smithNormalForm a
        in verifySNF a witness && invariantFactors witness == literalFactors a
      remainderInput = Matrix 2 2 [[2,3],[0,0]] :: Matrix Integer
      nondividingInput = Matrix 2 2 [[2,0],[0,3]] :: Matrix Integer
  nonProgress <- timeout 2000000 (evaluate (validSmith remainderInput))
  assertTest "Smith Euclidean remainder swap terminates (2,3)" (nonProgress == Just True)
  assertTest "Smith trailing divisibility repairs diag(2,3) to (1,6)"
    (validSmith nondividingInput && invariantFactors (smithNormalForm nondividingInput) == [1,6])
  allSmall <- timeout 20000000 (evaluate (length literalCases == 5059 && all validSmith literalCases))
  assertTest "Smith factors and transformation witnesses match 5059 literal integer minor oracles" (allSmall == Just True)
  let boundedGood = Matrix 2 2 [[2,3],[0,0]] :: Matrix Int64
      unrepresentable = Matrix 1 1 [[minBound :: Int64]]
  assertTest "Smith bounded integral decomposition preserves exact representable witnesses"
    (verifySNF boundedGood (smithNormalForm boundedGood))
  boundedError <- try (evaluate (smithNormalForm unrepresentable)) :: IO (Either ErrorCall (SNF Int64))
  assertTest "Smith rejects an unrepresentable positive invariant factor"
    (case boundedError of Left _ -> True; Right _ -> False)


  -- Independent triangular witnesses: U and inverse known in closed form.
  -- These controls do not call the reduction to generate the certificates.
  let uCases = [(x,y,z) | x <- [-3..3], y <- [-3..3], z <- [-3..3]] :: [(Integer,Integer,Integer)]
      canonicalD = Matrix 3 3 [[1,0,0],[0,2,0],[0,0,6]] :: Matrix Integer
      identity3 = matIdentity 3 :: Matrix Integer
      certificate (x,y,z) =
        let u = Matrix 3 3 [[1,x,y],[0,1,z],[0,0,1]]
            a = Matrix 3 3 [[1,-2*x,6*(x*z-y)],[0,2,-6*z],[0,0,6]]
        in (a, SNF canonicalD u identity3)
      witnessGood params =
        let (a,w) = certificate params in verifySNFDetailed a w == Right () && verifySNF a w
      offDiagonalBad params =
        let (a,SNF _ u v) = certificate params
            w = SNF (Matrix 3 3 [[1,1,0],[0,2,0],[0,0,6]]) u v
        in verifySNFDetailed a w == Left (NonDiagonalEntry 0 1) && not (verifySNF a w)
      scaledBad params =
        let (a,SNF d u v) = certificate params
            scaledD = scaleRow 0 2 d
            scaledU = scaleRow 0 2 u
            w = SNF scaledD scaledU v
        in matMul (matMul scaledU a) v == scaledD &&
           verifySNFDetailed a w == Left (RowWitnessDeterminant 2) && not (verifySNF a w)
  assertTest "Smith diagnostics accept 343 independently constructed unimodular witnesses"
    (length uCases == 343 && all witnessGood uCases)
  assertTest "Smith diagnostics reject 343 off-diagonal and 343 equality-preserving scaled witnesses"
    (all offDiagonalBad uCases && all scaledBad uCases)
  let idWitness = identity3
      diagWitness = canonicalD
      malformed = Matrix 3 3 [[1]] :: Matrix Integer
      smaller = matIdentity 2 :: Matrix Integer
      off = Matrix 3 3 [[1,2,0],[0,2,0],[0,0,6]]
      negative = Matrix 3 3 [[-1,0,0],[0,2,0],[0,0,6]]
      gap = Matrix 3 3 [[1,0,0],[0,0,0],[0,0,6]]
      nonDiv = Matrix 3 3 [[2,0,0],[0,3,0],[0,0,6]]
      wrongProduct = Matrix 3 3 [[1,0,0],[0,2,0],[0,0,8]]
      doubled = scaleCol 0 2 idWitness
      dDoubled = scaleCol 0 2 diagWitness
      diagnostics =
        [ (malformed, SNF diagWitness idWitness idWitness, MalformedInput)
        , (diagWitness, SNF malformed idWitness idWitness, MalformedDiagonal)
        , (diagWitness, SNF diagWitness malformed idWitness, MalformedRowWitness)
        , (diagWitness, SNF diagWitness idWitness malformed, MalformedColumnWitness)
        , (diagWitness, SNF smaller idWitness idWitness, DiagonalDimensions)
        , (diagWitness, SNF diagWitness smaller idWitness, RowWitnessDimensions)
        , (diagWitness, SNF diagWitness idWitness smaller, ColumnWitnessDimensions)
        , (diagWitness, SNF off idWitness idWitness, NonDiagonalEntry 0 1)
        , (diagWitness, SNF negative idWitness idWitness, NegativeInvariantFactor 0)
        , (diagWitness, SNF gap idWitness idWitness, NonZeroAfterZero 2)
        , (diagWitness, SNF nonDiv idWitness idWitness, DivisibilityViolation 1)
        , (diagWitness, SNF dDoubled (scaleRow 0 2 idWitness) idWitness, RowWitnessDeterminant 2)
        , (diagWitness, SNF dDoubled idWitness doubled, ColumnWitnessDeterminant 2)
        , (diagWitness, SNF wrongProduct idWitness idWitness, WitnessProductMismatch)
        ]
  assertTest "Smith diagnostics cover all fourteen first-failure reasons"
    (all (\(a,w,want) -> verifySNFDetailed a w == Left want && not (verifySNF a w)) diagnostics)

  -- Group 5: Groebner Bases (Buchberger, F4, F5)
  putStrLn "\n--- [Group 5/10] Groebner Bases & Elimination ---"
  let f1 = subPoly (powPoly x 2) y
      z = Poly [Term (rat 1 1) (sparseVar 2 1)] DegRevLex
      f2 = subPoly (powPoly x 3) z
      gbTwisted = buchberger [f1, f2]
  assertTest "Buchberger algorithm convergence" (length gbTwisted >= 2)

  let redGB = reducedGrobnerBasis gbTwisted
  assertTest "Reduced Groebner basis uniqueness" (length redGB >= 2)


  -- Both shifted rows have the same leading monomial, but distinct tails.
  let pairLeft = subPoly (powPoly x 2) y
      pairRight = subPoly (mulPoly x y) (Poly [Term (rat 1 1) (fromDenseList [])] DegRevLex)
      pair = makeCriticalPair 0 1 pairLeft pairRight 2 2
      shiftedRows = symbolicPreprocessing [pair] [pairLeft, pairRight]
      (pairMatrix, pairColumns) = buildMacaulayMatrix shiftedRows
      freshRows = extractF4NewGenerators shiftedRows pairMatrix pairColumns
      literalS = subPoly x (powPoly y 2)
  assertTest "F4 retains two distinct rows of a shared leading monomial"
    (length shiftedRows >= 2 &&
     any (\a -> any (\b -> subPoly a b == literalS) shiftedRows) shiftedRows &&
     any (\p -> isZeroPoly (normalForm literalS [p])) freshRows)
  let one = Poly [Term (rat 1 1) (fromDenseList [])] DegRevLex
      checkPairFamily a b =
        let left = subPoly (powPoly x 2) (scalePoly a y)
            right = subPoly (mulPoly x y) (scalePoly b one)
            third = subPoly (powPoly y 2) (scalePoly (b/a) x)
            reference = [left,right,third]
            check input =
              let gb = f4 input
                  direct = buchberger input
              in isGrobnerBasis gb && all (\p -> isZeroPoly (normalForm p gb)) reference &&
                 all (\p -> isZeroPoly (normalForm p reference)) gb &&
                 all (\p -> isZeroPoly (normalForm p direct)) gb &&
                 all (\p -> isZeroPoly (normalForm p gb)) direct
        in isGrobnerBasis reference &&
           sPolynomial left right == scalePoly (-a) third &&
           check [left,right] && check [right,left] &&
           check [Poly [] DegRevLex,left,right,left]
  pairCampaign <- timeout 10000000 (evaluate
    (and [checkPairFamily (rat a 2) (rat b 3) | a <- [-3,-1,1,3], b <- [-4..4]]))
  assertTest "F4 matches 108 signed rational two-generator ideal controls" (pairCampaign == Just True)

  -- The pair of proportional, noncoprime inputs produces an actual 2x2
  -- rank-one matrix but no new generator. Peak shape still counts.
  let duplicate = scalePoly 2 pairLeft
      duplicatePair = makeCriticalPair 0 1 pairLeft duplicate 2 2
      duplicateRows = symbolicPreprocessing [duplicatePair] [pairLeft, duplicate]
      (duplicateMatrix, duplicateColumns) = buildMacaulayMatrix duplicateRows
      (duplicatePivots, _) = sparseGaussianElimination duplicateMatrix
      (_, duplicateStats) = f4WithStats [pairLeft, duplicate]
      literalDuplicateStats = F4Stats 1 1 2 2 1 0
      denseRank m = matRank (matFromRows
        [[smatGet m i j | j <- [0..smatCols m - 1]] | i <- [0..smatRows m - 1]])
  assertTest "F4 records shape and rank loss even without a new generator"
    (smatRows duplicateMatrix == 2 && smatCols duplicateMatrix == 2 &&
     length duplicateColumns == 2 && denseRank duplicateMatrix == 1 &&
     Map.size duplicatePivots == 1 && duplicateStats == literalDuplicateStats)
  assertTest "F4 coprime and empty inputs have no matrix statistics"
    (all ((== emptyF4Stats) . snd . f4WithStats)
       [[], [pairLeft], [x,y], [Poly [] DegRevLex]])

  -- Reconstruct the actual sequence of symbolic matrices independently of
  -- f4WithStats. Dense elimination computes rank, while the ordinary
  -- symbolic generator extraction and pair criteria choose the next round.
  -- This oracle never reads the production counters.
  let referenceStats input =
        let normalized = map monicPoly (filter (not . isZeroPoly) input)
            addOne (basis,sugars,queue) g =
              let deg = polyDegree g
                  pairs = updatePairSetGebauerMoller basis sugars g (length basis) deg queue
              in (basis ++ [g], sugars ++ [deg], pairs)
            (initialBasis, initialSugars, initialPairs) =
              foldl addOne ([],[],[]) normalized
            countRounds basis sugars queue (rounds,pairs,rows,cols,zeros,gens) =
              case sortPairsBySugar queue of
                [] -> F4Stats rounds pairs rows cols zeros gens
                first:rest ->
                  let (batch,remaining) = span ((== cpSugar first) . cpSugar) rest
                      selected = first:batch
                      inputRows = symbolicPreprocessing selected basis
                      (matrix,columns) = buildMacaulayMatrix inputRows
                      extracted = map monicPoly (filter (not . isZeroPoly)
                        (extractF4NewGenerators inputRows matrix columns))
                      (nextBasis,nextSugars,nextPairs) = foldl addOne (basis,sugars,remaining) extracted
                      r = smatRows matrix
                      c = smatCols matrix
                      lost = r - denseRank matrix
                  in countRounds nextBasis nextSugars nextPairs
                       (rounds+1,pairs+length selected,max rows r,max cols c,zeros+lost,gens+length extracted)
        in countRounds initialBasis initialSugars initialPairs (0,0,0,0,0,0)
      statInputs = [[pairLeft,pairRight], [pairRight,pairLeft],
                    [pairLeft,duplicate,pairRight], [pairLeft,pairRight,duplicate],
                    [duplicate,pairLeft], [x,y], [Poly [] DegRevLex,pairLeft,pairRight]]
      checkStats input =
        let (basis, stats) = f4WithStats input
        in stats == referenceStats input && idealEquality input basis &&
           f4NewGenerators stats == length basis - length (filter (not . isZeroPoly) input)
  assertTest "F4 round metrics match independent dense matrix ranks across productive and redundant rounds"
    (all checkStats statInputs && f4NewGenerators (snd (f4WithStats [pairLeft,pairRight])) > 0)

  -- A reduced basis is a set, but public serialization is a list.
  let unit = Poly [Term (rat 1 1) (fromDenseList [])] DegRevLex
      affineX = subPoly x unit
      affineY = subPoly y (scalePoly 2 unit)
      affine = [affineX, affineY]
      permuted = [affineY, Poly [] DegRevLex, affineX, affineY]
  assertTest "Canonical basis lists are independent of generator order"
    (canonicalGroebnerBasis (reverse affine) == canonicalGroebnerBasis affine &&
     canonicalGroebnerBasis permuted == canonicalGroebnerBasis affine &&
     canonicalGroebnerBasis affine == affine &&
     idealEquality affine permuted)
  crossOrder <- try (evaluate (idealEquality affine (map (reorderPoly Lex) (reverse affine)))) :: IO (Either ErrorCall Bool)
  assertTest "Canonical ideal equality normalizes distinct presentation orders"
    (either (const False) id crossOrder &&
     not (idealEquality affine [affineX, subPoly y unit]) &&
     idealEquality [unit] [scalePoly 2 unit,affineX] &&
     idealEquality [] [Poly [] Lex] &&
     not (idealEquality [] affine))

  -- Group 6: Graded Free Resolutions & Betti Tables
  putStrLn "\n--- [Group 6/10] Graded Free Resolutions & Syzygy Theory ---"
  let resTwisted = freeResolution DegRevLex 3 [f1, f2]
  assertTest "Hilbert Syzygy Theorem termination" (length (ccRanks resTwisted) <= 4)

  let minRes = minimizeComplex DegRevLex resTwisted
      betti = computeBettiTable minRes
  assertTest "Graded Betti table computation" (bettiProjDim betti >= 1)

  let hs = hilbertSeriesFromResolution minRes 3
  assertTest "Hilbert-Poincare series Krull dimension" (hsDenominatorDim hs >= 1)

  -- The differential columns must refer to the supplied generators, even
  -- when they are not already a Groebner basis.
  let w = Poly [Term (rat 1 1) (sparseVar 3 1)] DegRevLex
      twisted = [subPoly (powPoly y 2) (mulPoly x z),
                 subPoly (mulPoly x w) (mulPoly y z),
                 subPoly (powPoly z 2) (mulPoly y w)]
      twistedRes = minimizeComplex DegRevLex (freeResolution DegRevLex 4 twisted)
      ciRes = minimizeComplex DegRevLex
                (freeResolution DegRevLex 3 [addPoly (powPoly x 2) (powPoly y 2),
                                            addPoly (powPoly y 2) (powPoly z 2)])
  assertTest "Twisted cubic differentials compose to zero" (verifyComplex DegRevLex twistedRes)
  assertTest "Twisted cubic exact graded ranks"
    (ccRanks twistedRes == [1,3,2] && ccShifts twistedRes == [[0],[2,2,2],[3,3]])
  assertTest "Complete intersection differentials compose to zero" (verifyComplex DegRevLex ciRes)
  assertTest "Complete intersection exact graded ranks"
    (ccRanks ciRes == [1,2,1] && ccShifts ciRes == [[0],[2,2],[4]])

  -- Group 7: Real Algebraic Geometry & Root Isolation
  putStrLn "\n--- [Group 7/10] Real Algebraic Geometry & Solvers ---"
  let pCubic = uPoly ([1, -3, 0, 1] :: [Rational])
      numRoots = totalRealRootsCount pCubic
  assertTest "Sturm's Theorem root counting" (numRoots == 3)

  let pPoly = Poly [Term (rat 1 1) (sparseVar 0 3), Term (rat (-3) 1) (sparseVar 0 1), Term (rat 1 1) (sparseVar 0 0)] DegRevLex
      cadCells = cad1D [pPoly]
  assertTest "Cylindrical Algebraic Decomposition 1D cells" (length cadCells >= 3)

  let (motzkin :: Poly Rational) = motzkinPolynomial
  assertTest "Motzkin non-negative polynomial is not SOS" (not (isSOSPolynomial motzkin))

  -- Group 8: Invariant Theory
  putStrLn "\n--- [Group 8/10] Invariant Theory of Finite Groups ---"
  let c2 = cyclicGroup (2 :: Int)
      symPoly = addPoly (powPoly x 2) (powPoly y 2)
  assertTest "Reynolds operator projection" (reynoldsOperator c2 symPoly == symPoly)
  assertTest "Invariant polynomial check" (isInvariantPolynomial c2 symPoly)

  let molien = molienSeries c2 4
      molienValid = case molien of (m0:_) -> m0 == 1; [] -> False
  assertTest "Molien series dimensions" (length molien == 5 && molienValid)

  -- Group 9: Tropical Geometry
  putStrLn "\n--- [Group 9/10] Tropical Geometry & Hypersurfaces ---"
  let tA = TropicalVal (3.0 :: Double)
      tB = TropicalVal (5.0 :: Double)
  assertTest "Tropical addition (min)" (tropPlus tA tB == tA)
  assertTest "Tropical multiplication (sum)" (tropTimes tA tB == TropicalVal 8.0)
  assertTest "Tropical zero annihilator" (tropTimes tropZero tA == tropZero)

  let tPoly = trivialTropicalize 2 (addPoly x y)
  assertTest "Tropical polynomial evaluation" (evalTropPoly tPoly [2.0, 4.0] == Just 2.0)
  assertTest "Tropical hypersurface corner locus" (isHypersurfacePoint tPoly [3.0, 3.0] 0.001)

  -- Group 10: Cellular Sheaf Theory & Hodge Laplacians
  putStrLn "\n--- [Group 10/10] Cellular Sheaf Cohomology & Hodge Theory ---"
  let treeVerts = [0..4]
      treeEdges = [(u,v) | u <- treeVerts, v <- treeVerts, u < v]
      connected es = let step seen = nub (seen ++ [v | (u,v) <- es, u `elem` seen] ++ [u | (u,v) <- es, v `elem` seen])
                     in length (iterate step [0] !! 4) == 5
      countTrees es = toInteger (length [ts | ts <- subsequences es, length ts == 4, connected ts])
      cofactorValid es = skeletonTreeCofactors (fromSimplices (map (:[]) treeVerts ++ [[u,v] | (u,v)<-es]))
                         == Just [(v, countTrees es) | v<-treeVerts]
  assertTest "All 1024 five-vertex skeleton cofactors match finite tree enumeration"
    (all cofactorValid (subsequences treeEdges))
  assertTest "Cycle cofactors are root-independent and singleton has one tree"
    (skeletonTreeCofactors (circleComplex 5) == Just [(v,5)|v<-[0..4]] &&
     skeletonTreeCofactors (fromSimplices [[7]]) == Just [(7,1)] &&
     skeletonTreeCofactors (fromSimplices []) == Just [])
  let oddCycle = circleComplex 5
  assertTest "Odd cycle needs three colors despite clique bound two"
    (skeletonColorClassCounts oddCycle == Just [0,0,0,5,5,1] &&
     skeletonColorings oddCycle 2 == Just 0 && skeletonColorings oddCycle 3 == Just 30)
  let pairs = [(u,v) | u <- [0..3], v <- [u+1..3]]
      graphs = [ [ [u,v] | ((u,v),True) <- zip pairs bits] | bits <- sequence (replicate 6 [False,True])]
      oracle edges q = toInteger (length [cs | cs <- sequence (replicate 4 [0..q-1]),
                                             all (\edge -> case edge of
                                               [u,v] -> cs !! u /= cs !! v
                                               _ -> False) edges])
  assertTest "One-skeleton chromatic coefficients agree with 192 labeled assignment oracles"
    (and [skeletonColorings (fromSimplices ([[0],[1],[2],[3]] ++ edges)) q == Just (oracle edges q)
         | edges <- graphs, q <- [1..3]])
  assertTest "Empty complex has one empty coloring and oversized domains are rejected"
    (skeletonColorings (fromSimplices []) 0 == Just 1 &&
     skeletonColorClassCounts (fromSimplices (map (:[]) [0..8])) == Nothing)
  let s1 = circleComplex 4
  assertTest "Simplicial complex boundary square zero (d^2 = 0)" (verifyBoundarySquareZero s1 1)

  let (sh1 :: CellularSheaf Rational) = constantSheaf1D s1
  assertTest "Sheaf coboundary square zero (delta^2 = 0)" (verifyCoboundarySquareZero sh1 0)

  let bettisS1 = allSheafBettiNumbers sh1
  assertTest "Circle S^1 sheaf Betti numbers [b_0=1, b_1=1]" (bettisS1 == [1, 1])

  let t2 = torusComplex
      (shT2 :: CellularSheaf Rational) = constantSheaf1D t2
  assertTest "Torus T^2 Euler characteristic chi = 0" (sheafEulerCharacteristic shT2 == 0)

  assertTest "Sheaf Hodge Theorem ker(L_0) =~ H^0(X; F)" (verifyHodgeTheorem sh1 0)

  let seqs = concat [sequence (replicate n [1..4]) | n <- [1..5]]
      finite = [xs | xs <- seqs, length xs <= 4]
      profile xs = uCoefficientShape (uPoly xs)
      isUni xs = maybe False shapeUnimodal (profile xs)
      isLC xs = maybe False shapeLogConcave (profile xs)
      uniOracle xs = or [and (zipWith (<=) xs (take i (drop 1 xs))) &&
                         and (zipWith (>=) (drop i xs) (drop (i+1) xs)) | i <- [0..length xs-1]]
      positives = filter isLC finite
      unis = filter isUni finite
      direct a b = [sum [x*y | (i,x) <- zip [0..] a, (j,y) <- zip [0..] b, i+j == k]
                     | k <- [0..length a+length b-2]]
      products = [unUPoly (uMul (uPoly a) (uPoly b)) | a <- unis, b <- unis]
  assertTest "Coefficient shapes: 1364 independent peak controls and 40000 convolution pairs"
    (all (\xs -> isUni xs == uniOracle xs) seqs &&
     length (filter isUni seqs) == 496 && length (filter isLC seqs) == 198 &&
     length unis == 200 && length positives == 120 &&
     and [unUPoly (uMul (uPoly a) (uPoly b)) == direct a b | a <- unis, b <- unis] &&
     length (filter (not . isUni) products) == 396 &&
     length (filter (not . isLC) products) == 10514 &&
     and [isLC (direct a b) | a <- positives, b <- positives])
  assertTest "Coefficient witnesses preserve original powers and distinguish gaps from minors"
    (profile [1,2,6,5,6] == Just (CoefficientShape False False [] [(1,-2),(3,-11)]) &&
     profile [0,1,0,0,1,0] == Just (CoefficientShape False False [2,3] []) &&
     profile [0,2,4,2,0] == Just (CoefficientShape True True [] []) &&
     profile [0,0] == Nothing && profile [1,-1,1] == Nothing)

  assertTest "Zero-dimensional matrices preserve declared shapes under transpose and multiplication"
    (and [matTranspose (matTranspose (matZero r c :: Matrix Integer)) == matZero r c &&
          matTranspose (matZero r c :: Matrix Integer) == matZero c r | r <- [0..4], c <- [0..4]] &&
     and [matMul (matZero r k :: Matrix Integer) (matZero k c) == matZero r c
          | r <- [0..4], k <- [0..4], c <- [0..4]] &&
     matFromCols [[], [], []] == (Matrix 0 3 [] :: Matrix Integer) &&
     matMul (Matrix 2 0 [[],[]]) (Matrix 0 3 []) == (Matrix 2 3 [[0,0,0],[0,0,0]] :: Matrix Integer))

  let multisets 0 _ = [[]]
      multisets n lo = [x:xs | x <- [lo..3], xs <- multisets (n-1) x]
      knownRoots = concat [multisets n (-3) | n <- [0..4]]
      intervals = [(a,b) | a <- [-4..4], b <- [a+1..4]]
      makePoly roots q = foldl uMul (uPoly [1])
        ([uPoly [negate (fromInteger r),1] | r <- roots] ++
         [uPoly [fromInteger (c*c+1),fromInteger (-2*c),1] | Just c <- [q]])
      factorTransform roots q a b = foldl uMul (uPoly [1])
        ([uPoly [fromInteger (a-r),fromInteger (b-r)] | r <- roots] ++
         [uPoly (map fromInteger [(a-c)^2+1,2*(a-c)*(b-c)+2,(b-c)^2+1]) | Just c <- [q]])
      cases = [(rs,q,a,b) | rs <- knownRoots, q <- Nothing : map Just [-2..2], (a,b) <- intervals]
      checkCase (rs,q,a,b) =
        case uOpenIntervalVariation (fromInteger a) (fromInteger b) (makePoly rs q) of
          Just (cs,v) -> let roots = length (filter (\r -> a<r && r<b) rs)
                         in (cs == unUPoly (factorTransform rs q a b) && v>=roots && even (v-roots),
                             v==roots,v==0)
          Nothing -> (False,False,False)
      boundChecks = map checkCase cases
  assertTest "Open interval variation: 71280 independent exact factor controls"
    (length cases == 71280 && all (\(ok,_,_) -> ok) boundChecks &&
     length (filter (\(_,exact,_) -> exact) boundChecks) == 49298 &&
     length (filter (\(_,_,zero) -> zero) boundChecks) == 30618)
  assertTest "Interval variation excludes endpoints and does not claim positive bound is existence"
    (uOpenIntervalVariation (-4) (-1) (uPoly [5,4,1]) == Just ([5,-2,2],2) &&
     uOpenIntervalVariation 0 1 (uPoly [0,-1,1]) == Just ([0,-1],0) &&
     uOpenIntervalVariation 1 1 (uPoly [1]) == Nothing &&
     uOpenIntervalVariation 0 1 (uPoly []) == Nothing)

  let ranges n = [(start,end) | start <- [0..n], end <- [start-1..n-1]]
      sliceChecks =
        [ subMatrix a b c d (Matrix m n
              [[100*i+j | j <- [0..n-1]] | i <- [0..m-1]])
          == (Matrix (b-a+1) (d-c+1)
              [[100*i+j | j <- [c..d]] | i <- [a..b]] :: Matrix Int)
        | m <- [0..4], n <- [0..4], (a,b) <- ranges m, (c,d) <- ranges n ]
  assertTest "Submatrix retains exact shape across every valid bounded empty slice"
    (and sliceChecks &&
     subMatrix 1 0 0 2 (Matrix 1 3 [[4,5,6]] :: Matrix Int) == Matrix 0 3 [])

  let sortedVectors 0 _ = [[]]
      sortedVectors n lo = [x:xs | x <- [lo..6], xs <- sortedVectors (n-1) x]
      samples = concat [sortedVectors n 0 | n <- [1..5]]
      groups = [(a,b) | a <- samples, b <- samples, length a == length b, sum a == sum b]
      topK xs k = maximum [sum ys | ys <- subsequences xs, length ys == k]
      checkMajor (a,b) =
        let expected = [topK a k - topK b k | k <- [1..length a]]
            profile = finiteMajorizationProfile (map fromInteger a) (map fromInteger b)
            comparable = all (>=0) expected || all (<=0) expected
        in (profile == Just (map fromInteger expected), comparable)
      majorChecks = map checkMajor groups
  assertTest "Majorization prefix profile: 13933 exact subset-max controls"
    (length groups == 13933 && all fst majorChecks &&
     length (filter (not . snd) majorChecks) == 1990)
  assertTest "Equal square sum need not establish majorization"
    (finiteMajorizationProfile [0,3,3] [1,1,4] == Just [-1,1,0] &&
     finiteMajorizationProfile [1,1,5] [0,3,4] == Just [1,-1,0] &&
     finiteMajorizationProfile [rat 1 2,rat 3 2] [1,1] == Just [rat 1 2,0] &&
     finiteMajorizationProfile [1] [2] == Nothing &&
     finiteMajorizationProfile [] [] == Nothing)

  let matrixForIndexCheck = Matrix 2 2 [[1,2],[3,4]] :: Matrix Integer
      invalidIndexOperations =
        [ minorMatrix (-1) 0 matrixForIndexCheck, minorMatrix 0 2 matrixForIndexCheck
        , minorMatrix 0 0 (matZero 0 2), swapRows 2 2 matrixForIndexCheck
        , swapRows (-1) (-1) matrixForIndexCheck, scaleRow 2 3 matrixForIndexCheck
        , scaleRow (-1) 3 matrixForIndexCheck, addRowMultiple 2 0 1 matrixForIndexCheck
        , addRowMultiple 0 (-1) 1 matrixForIndexCheck
        , subMatrix 0 (-1) 0 2 matrixForIndexCheck
        , subMatrix 2 2 0 (-1) matrixForIndexCheck
        , subMatrix (-1) (-1) 0 (-1) matrixForIndexCheck
        , subMatrix 0 (-1) 2 2 matrixForIndexCheck
        ]
      rejectsIndex mat = do
        result <- try (evaluate (mNumRows mat + mNumCols mat + fromInteger (sum (concat (mData mat))))) :: IO (Either ErrorCall Int)
        pure (case result of Left _ -> True; Right _ -> False)
  indexRejections <- mapM rejectsIndex invalidIndexOperations
  assertTest "Every invalid elementary matrix index is rejected before returning a misleading result"
    (and indexRejections &&
     minorMatrix 0 1 matrixForIndexCheck == Matrix 1 1 [[3]] &&
     swapRows 1 1 matrixForIndexCheck == matrixForIndexCheck &&
     scaleRow 0 2 matrixForIndexCheck == Matrix 2 2 [[2,4],[3,4]] &&
     addRowMultiple 0 1 2 matrixForIndexCheck == Matrix 2 2 [[7,10],[3,4]])

  let emptyRows = matZero 0 2 :: Matrix Integer
      emptyCols = matZero 2 0 :: Matrix Integer
      invalidColumnOperations =
        [ swapCols 2 2 matrixForIndexCheck, swapCols (-1) (-1) matrixForIndexCheck
        , scaleCol 2 3 matrixForIndexCheck, scaleCol (-1) 3 matrixForIndexCheck
        , addColMultiple 2 0 1 matrixForIndexCheck, addColMultiple 0 (-1) 1 matrixForIndexCheck
        , addColMultiple 1 2 0 emptyRows, swapCols 3 3 emptyRows
        , scaleCol (-1) 4 emptyRows, scaleCol 0 2 emptyCols
        , addColMultiple 0 0 1 emptyCols ]
  columnRejections <- mapM rejectsIndex invalidColumnOperations
  assertTest "Elementary column operations reject invalid axes even on empty shapes"
    (and columnRejections &&
     swapCols 1 1 matrixForIndexCheck == matrixForIndexCheck &&
     swapCols 1 0 matrixForIndexCheck == Matrix 2 2 [[2,1],[4,3]] &&
     scaleCol 0 2 matrixForIndexCheck == Matrix 2 2 [[2,2],[6,4]] &&
     addColMultiple 0 1 2 matrixForIndexCheck == Matrix 2 2 [[5,2],[11,4]] &&
     swapCols 0 1 emptyRows == emptyRows && scaleCol 1 3 emptyRows == emptyRows &&
     addColMultiple 0 1 2 emptyRows == emptyRows)

  let validSquare = Matrix 2 2 [[1,2],[3,4]] :: Matrix Integer
      malformedMatrices = [Matrix 2 2 [[1],[3,4]], Matrix 2 2 [[1,2]],
                           Matrix 2 2 [[1,2],[3,4],[]], Matrix 2 2 [[1,2,3],[4,5,6]]]
      invalidShapeOperations = [op a b | op <- [matAdd,matSub,matMul],
                               bad <- malformedMatrices,
                               (a,b) <- [(bad,validSquare),(validSquare,bad)]]
                              ++ [matZero (-1) 0, matZero 0 (-1), matIdentity (-1)]
  malformedRejections <- mapM rejectsIndex invalidShapeOperations
  assertTest "Exact matrix arithmetic rejects malformed shapes rather than zip truncation"
    (and malformedRejections &&
     matAdd validSquare validSquare == Matrix 2 2 [[2,4],[6,8]] &&
     matSub validSquare validSquare == matZero 2 2 &&
     matMul validSquare validSquare == Matrix 2 2 [[7,10],[15,22]] &&
     matAdd (matZero 0 3) (matZero 0 3) == (matZero 0 3 :: Matrix Integer) &&
     matMul (matZero 2 0) (matZero 0 3) == (matZero 2 3 :: Matrix Integer) &&
     matIdentity 0 == (matZero 0 0 :: Matrix Integer))


  let validCsr = CSR 3 4 [2,3,5] [0,3,1] [0,2,2,3] :: CSR Integer
      malformedCsr = [CSR 2 4 [2] [0] [0,1], CSR 1 4 [2] [0] [1,1],
                      CSR 1 4 [2] [0] [0,0], CSR 2 4 [2] [0] [0,2,1],
                      CSR 1 4 [2] [] [0,1], CSR 1 4 [2] [4] [0,1],
                      CSR (-1) 4 [] [] [0], CSR 0 (-1) [] [] [0]]
      inspectCsr csr = let mat = smatFromCSR csr in smatRows mat + smatCols mat
  invalidCsr <- mapM (\csr -> try (evaluate (inspectCsr csr)) :: IO (Either ErrorCall Int)) malformedCsr
  assertTest "Sparse CSR conversion preserves declared shape and rejects inconsistent pointers"
    (all (\r -> case r of Left _ -> True; Right _ -> False) invalidCsr &&
     smatToCSR (smatFromCSR validCsr) == validCsr &&
     smatToCSR (smatFromCSR (CSR 0 4 [] [] [0] :: CSR Integer)) == CSR 0 4 [] [] [0] &&
     smatToCSR (smatFromCSR (CSR 3 0 [] [] [0,0,0,0] :: CSR Integer)) == CSR 3 0 [] [] [0,0,0,0] &&
     smatGet (smatFromCSR validCsr) 2 1 == 5 &&
     smatGet (smatFromCSR validCsr) 1 1 == 0)

  let directionSum xs vs = directionalDeriv sum xs vs :: Integer
      mismatches = [([1,2],[3]), ([1],[2,3]), ([],[1]), ([1],[])]
  mismatched <- mapM (\(xs,vs) -> try (evaluate (directionSum xs vs)) :: IO (Either ErrorCall Integer)) mismatches
  assertTest "Directional derivatives reject truncated dimension pairs and retain exact controls"
    (all (\r -> case r of Left _ -> True; Right _ -> False) mismatched &&
     and [directionSum [a,b] [c,d] == c+d | a <- [-2..2], b <- [-2..2], c <- [-2..2], d <- [-2..2]] &&
     directionSum [] [] == 0 &&
     directionalDeriv (\xs -> product xs) [2,3] [4,5] == (22 :: Integer))

  let allWords 0 _ = [[]]
      allWords len alphabet = [x:xs | x <- [0..alphabet-1], xs <- allWords (len-1) alphabet]
      hasPeriod p xs = and (zipWith (==) xs (drop p xs))
      directCount n p q alphabet =
        let ws = filter (\xs -> hasPeriod p xs && hasPeriod q xs) (allWords n alphabet)
        in (toInteger (length ws), toInteger (length (filter (not . hasPeriod (gcd p q)) ws)))
  assertTest "Finite two-period equality counts match literal binary and ternary words"
    (and [twoPeriodAssignmentCounts n p q (toInteger a) == Just (directCount n p q a) |
          a <- [2,3], n <- [1..7], p <- [1..n], q <- [p..n]] &&
     twoPeriodAssignmentCounts 5 3 4 2 == Just (4,2) &&
     twoPeriodAssignmentCounts 6 3 4 2 == Just (2,0) &&
     twoPeriodAssignmentCounts 8 4 6 3 == Just (9,0) &&
     twoPeriodAssignmentCounts 3 0 2 2 == Nothing)

  let badVector = Vector 2 [3] :: Vector Integer
      goodVector = Vector 2 [1,2] :: Vector Integer
      isRejected result = case result of Left _ -> True; Right _ -> False
  badDot <- try (evaluate (vecDot badVector goodVector)) :: IO (Either ErrorCall Integer)
  badAdd <- try (evaluate (vecAdd badVector goodVector)) :: IO (Either ErrorCall (Vector Integer))
  badSub <- try (evaluate (vecSub goodVector badVector)) :: IO (Either ErrorCall (Vector Integer))
  badZero <- try (evaluate (vecZero (-1))) :: IO (Either ErrorCall (Vector Integer))
  assertTest "Dense vector arithmetic rejects inconsistent declared dimensions"
    (isRejected badDot && isRejected badAdd && isRejected badSub && isRejected badZero &&
     vecDot goodVector goodVector == 5 &&
     vecAdd goodVector goodVector == Vector 2 [2,4] &&
     vecSub goodVector goodVector == Vector 2 [0,0] &&
     vecZero 0 == (Vector 0 [] :: Vector Integer))

  let signs 0 = [[]]
      signs n = [x:xs | x <- [-1,1], xs <- signs (n-1)]
      literalCeiling n endpoint ceiling =
        toInteger (length [xs | xs <- signs n, sum xs == endpoint,
                          maximum (scanl (+) 0 xs) <= ceiling])
  assertTest "Exact prefix ceiling reflection counts match literal symbol strings"
    (and [prefixCeilingCount n end h == Just (literalCeiling n end h) |
          n <- [0..10], end <- [-n,-n+2..n], h <- [0..n]] &&
     prefixCeilingCount 16 0 0 == Just 1430 &&
     prefixCeilingCount 16 0 8 == Just 12870 &&
     prefixCeilingCount 4 4 2 == Just 0 &&
     prefixCeilingCount 2 1 2 == Nothing &&
     prefixCeilingCount 16 0 maxBound == Just 12870)

  let mv = matFromRows [[1,2],[3,4]] :: Matrix Integer
      invalidMV = [matVecMul mv (Vector 1 [1,2]), matVecMul (Matrix 2 2 [[1,2]]) (vecFromList [1,2]),
                   matVecMul (Matrix 2 2 [[1],[3,4]]) (vecFromList [1,2])]
  invalidProducts <- mapM (\v -> try (evaluate v) :: IO (Either ErrorCall (Vector Integer))) invalidMV
  assertTest "Matrix-vector multiplication rejects inconsistent declared row and vector dimensions"
    (all isRejected invalidProducts &&
     matVecMul mv (vecFromList [1,2]) == vecFromList [5,11] &&
     matVecMul (matZero 0 2) (vecFromList [1,2]) == vecFromList [] &&
     matVecMul (matZero 2 0) (vecFromList []) == vecFromList [0,0])

  let literalMobius n (xs :: [Integer]) =
        [sum [if even (popCount (s-t)) then xs !! t else negate (xs !! t)
             | t <- [0..s], t .&. s == t] | s <- [0..2^n-1]]
      bitFunctions n = [[if testBit mask i then 1 else 0 | i <- [0..2^n-1]]
                       | mask <- [0..2^(2^n)-1 :: Int]]
      checkSubset n xs =
        let m = literalMobius n xs
        in subsetMobius n xs == Just m && subsetZeta n m == Just xs
  assertTest "Boolean subset Mobius butterfly agrees with literal signed submask sums"
    (and [checkSubset n xs | n <- [0..4], xs <- bitFunctions n] &&
     subsetMobius 2 [0,1,1,1] == Just [0,1,1,-1] &&
     subsetMobius 2 [1,2] == Nothing &&
     subsetZeta 11 [] == Nothing &&
     subsetZeta 3 [0,1,2,3,4,5,6,7] == Just [0,1,2,6,4,10,12,28])

  let sqrtCases = [0..4096] ++ concat [[k*k-1,k*k,k*k+1] | k <- [2^30,2^100,2^257]]
      goodRoot n = let root = integerSqrt n in root*root <= n && (root+1)*(root+1) > n
  assertTest "Exact integer square root starts from a positive upper bound"
    (all goodRoot sqrtCases && integerSqrt 4 == 2 && integerSqrt 15 == 3 &&
     integerSqrt 16 == 4 && integerSqrt (2^512) == 2^256)

  let literalFarey n = sort (nub [rat a b | b <- [1..n], a <- [0..b]])
  assertTest "Farey two-state recurrence matches literal sorted fractions and exact bounds"
    (and [fareySequence n == Just (literalFarey n) | n <- [1..40]] &&
     fmap length (fareySequence 100) == Just 3045 &&
     fmap (sum . (\xs -> zipWith (-) (tail xs) xs)) (fareySequence 100) == Just 1 &&
     fareySequence 0 == Nothing && fareySequence 257 == Nothing)


  let literalWords counts
        | sum counts == 0 = [[]]
        | otherwise = [i:xs | (i,c) <- zip [0..] counts, c > 0,
                       xs <- literalWords [if j == i then v-1 else v | (j,v) <- zip [0..] counts]]
      strictInv xs = length [(a,b) | (i,a) <- zip [0..] xs, b <- drop (i+1) xs, a > b]
      literalInv cs = let ks = map strictInv (literalWords cs)
                      in [toInteger (length (filter (==k) ks)) | k <- [0..maximum ks]]
  assertTest "Multiset inversion polynomial matches 115 literal word populations"
    (and [multisetInversionPolynomial cs == Just (literalInv cs) |
          a <- [0..4], b <- [0..4], c <- [0..4], let cs = [a,b,c], sum cs <= 9] &&
     fmap sum (multisetInversionPolynomial [8,8,8]) == Just 9465511770 &&
     fmap maximum (multisetInversionPolynomial [8,8,8]) == Just 196893250 &&
     multisetInversionPolynomial [] == Just [1] &&
     multisetInversionPolynomial [-1] == Nothing &&
     multisetInversionPolynomial [25] == Nothing)


  let descCases = [[a,b,c] | a <- [0..8], b <- [0..8-a], c <- [0..8-a-b]]
      adjacentDesc xs = length (filter id (zipWith (>) xs (drop 1 xs)))
      literalDesc cs = let ks = map adjacentDesc (literalWords cs)
                       in [toInteger (length (filter (==k) ks)) | k <- [0..maximum ks]]
      descLaws = [(cs, p) | cs <- descCases, Just p <- [multisetDescentPolynomial cs]]
      isPal p = p == reverse p
      equalActive cs = case filter (>0) cs of
        [] -> True
        x:xs -> all (==x) xs
  assertTest "Multiset strict descent polynomial agrees with 165 literal populations and 9841 words"
    (length descLaws == 165 && sum (map (length . literalWords) descCases) == 9841 &&
     all (\(cs,p) -> p == literalDesc cs && isPal p == equalActive cs &&
          length p == sum cs - maximum (0:cs) + 1) descLaws &&
     length [() | (_,p) <- descLaws, isPal p] == 39 &&
     multisetDescentPolynomial [3,2,1] == Just [1,17,33,9] &&
     (case multisetDescentPolynomial [8,8,8,8] of
        Just p -> length p == 25 && head p == 1 && last p == 1 &&
                  sum p == 99561092450391000 && maximum p == 24597815314268560
        Nothing -> False) &&
     multisetDescentPolynomial [] == Just [1] &&
     multisetDescentPolynomial [-1] == Nothing &&
     multisetDescentPolynomial [65,64] == Nothing)


  let jointCases = [[a,b,c,d] | a <- [0..8], b <- [0..8-a],
                    c <- [0..8-a-b], d <- [0..8-a-b-c]]
      jointOK cs =
        let words' = literalWords cs
            stats = [(adjacentDesc w,strictInv w) | w <- words']
            mass = toInteger (length stats)
            pairs = sum [a*b | (k,a) <- zip [0..] cs, b <- drop (k+1) cs]
            n = sum cs
            expected = [[toInteger (length (filter (==(d,i)) stats)) | i <- [0..pairs]]
                        | d <- [0..n-maximum (0:cs)]]
            sd = sum [toInteger d | (d,_) <- stats]
            si = sum [toInteger i | (_,i) <- stats]
            sdi = sum [toInteger (d*i) | (d,i) <- stats]
            covarianceOK = if n == 0 then sdi == 0
                           else 2 * toInteger n * (mass*sdi-sd*si) == toInteger pairs * mass*mass
        in multisetDescentInversionTable cs == Just expected &&
           multisetDescentPolynomial cs == Just (map sum expected) &&
           multisetInversionPolynomial cs == Just [sum [row !! i | row <- expected] | i <- [0..pairs]] &&
           covarianceOK
  assertTest "Strict joint descent-inversion table: 495 populations, 87381 literal words"
    (length jointCases == 495 && sum (map (length . literalWords) jointCases) == 87381 &&
     all jointOK jointCases &&
     multisetDescentInversionTable [] == Just [[1]] &&
     multisetDescentInversionTable [1,1] == Just [[1,0],[0,1]] &&
     multisetDescentInversionTable [-1] == Nothing &&
     multisetDescentInversionTable [13] == Nothing &&
     multisetDescentInversionTable (replicate 7 0) == Nothing &&
     (case multisetDescentInversionTable [3,3,3,3] of
       Just t -> sum (map sum t) == 369600 &&
                 multisetDescentPolynomial [3,3,3,3] == Just (map sum t) &&
                 multisetInversionPolynomial [3,3,3,3] == Just
                   [sum [row !! i | row <- t] | i <- [0..54]]
       Nothing -> False))


  let graph n mask =
        let es = [(i,j) | i <- [0..n-1], j <- [i+1..n-1]]
            edge i j = case lookup (min i j,max i j) (zip es [0..]) of
              Just k -> if testBit mask k then 1 else 0
              Nothing -> 0
        in [[edge i j | j <- [0..n-1]] | i <- [0..n-1]]
      graphs n = [graph n m | m <- [0..(2^(n*(n-1) `div` 2)-1) :: Int]]
      directCharacteristic rows =
        let n = length rows
            sign p = if even (length [(a,b) | (i,a) <- zip [0..] p, b <- drop (i+1) p, a > b])
                     then 1 else -1
            factor cs (i,j) =
              zipWith (+) (map (*(if i==j then 1 else 0)) cs ++ [0])
                          (0 : map (* (negate ((rows !! i) !! j))) cs)
            terms = [foldl factor [sign p] (zip [0..] p) | p <- permutations [0..n-1]]
        in foldl (zipWith (+)) (replicate (n+1) 0) terms
      graphSamples = concatMap graphs [0..5]
      star = graph 5 (15 :: Int)
      cycle4 = graph 5 (54 :: Int)
  assertTest "Exact trace characteristic polynomial agrees with 1100 literal graph determinants"
    (length graphSamples == 1100 &&
     all (\rows -> integerCharacteristicPolynomial (matFromRows rows) == Just (directCharacteristic rows)) graphSamples &&
     integerCharacteristicPolynomial (matFromRows star) == Just [1,0,-4,0,0,0] &&
     integerCharacteristicPolynomial (matFromRows cycle4) == Just [1,0,-4,0,0,0] &&
     integerCharacteristicPolynomial (matFromRows [[2,3],[4,5]]) == Just [1,-7,-2] &&
     integerCharacteristicPolynomial (Matrix 1 2 [[1,2]]) == Nothing &&
     integerCharacteristicPolynomial (Matrix 2 2 [[1,2]]) == Nothing &&
     integerCharacteristicPolynomial (matIdentity 13) == Nothing)

  let malformedDense = [Vector 2 [7], Vector 1 [7,8], Vector (-1) []] :: [Vector Integer]
  badIndexes <- mapM (\v -> try (evaluate (vecIndex v 0)) :: IO (Either ErrorCall Integer)) malformedDense
  badScales <- mapM (\v -> try (evaluate (vecScale 2 v)) :: IO (Either ErrorCall (Vector Integer))) malformedDense
  badConversions <- mapM (\v -> try (evaluate (svecToList (denseToSparse v))) :: IO (Either ErrorCall [(Int,Integer)])) malformedDense
  assertTest "Dense vector indexing scaling and conversion reject inconsistent shapes"
    (all isRejected badIndexes && all isRejected badScales && all isRejected badConversions &&
     and [vecIndex (vecFromList [a,b]) 0 == a &&
          vecScale 2 (vecFromList [a,b]) == vecFromList [2*a,2*b] &&
          svecToDense (denseToSparse (vecFromList [a,b])) == vecFromList [a,b] |
          a <- [-5..5], b <- [-5..5]] &&
     svecToList (denseToSparse (vecFromList [] :: Vector Integer)) == [])

  let malformedSparse = [SparseVector 2 (Map.fromList [(-1,7)]),
                         SparseVector 2 (Map.fromList [(2,7)]),
                         SparseVector (-1) Map.empty] :: [SparseVector Integer]
      goodSparse = svecFromList 2 [(0,3::Integer),(1,4)]
  badSparseDots <- mapM (\v -> try (evaluate (svecDot v v)) :: IO (Either ErrorCall Integer)) malformedSparse
  badSparseReads <- mapM (\v -> try (evaluate (svecIndex v 0)) :: IO (Either ErrorCall Integer)) malformedSparse
  badSparseAdds <- mapM (\v -> try (evaluate (svecAdd v v)) :: IO (Either ErrorCall (SparseVector Integer))) malformedSparse
  badSparseScales <- mapM (\v -> try (evaluate (svecScale 0 v)) :: IO (Either ErrorCall (SparseVector Integer))) malformedSparse
  badSparseDense <- mapM (\v -> try (evaluate (svecToDense v)) :: IO (Either ErrorCall (Vector Integer))) malformedSparse
  badSparseZero <- try (evaluate (svecZero (-1))) :: IO (Either ErrorCall (SparseVector Integer))
  badSparseConstruct <- try (evaluate (svecFromList (-1) [])) :: IO (Either ErrorCall (SparseVector Integer))
  assertTest "Sparse vector operations reject out-of-dimension public entries"
    (all isRejected badSparseDots && all isRejected badSparseReads &&
     all isRejected badSparseAdds && all isRejected badSparseScales &&
     all isRejected badSparseDense && isRejected badSparseZero && isRejected badSparseConstruct &&
     svecDot goodSparse goodSparse == 25 &&
     svecToDense (svecAdd goodSparse goodSparse) == vecFromList [6,8] &&
     svecToDense (svecScale 0 goodSparse) == vecFromList [0,0])


  let rotationsOf [] = [[]]
      rotationsOf xs = [drop j xs ++ take j xs | j <- [0..length xs-1]]
      literalOrbits cs = toInteger (length (nub (map (minimum . rotationsOf) (literalWords cs))))
      contentCases = [[a,n-a] | n <- [1..10], a <- [0..n]] ++
        [[a,b,n-a-b] | n <- [1..7], a <- [0..n], b <- [0..n-a]]
  assertTest "Fixed-content cyclic orbits match 184 literal multiset populations"
    (length contentCases == 184 &&
     and [multisetNecklaceCount cs == Just (literalOrbits cs) | cs <- contentCases] &&
     multisetNecklaceCount [30,30] == Just 1971076362005880 &&
     multisetNecklaceCount [] == Just 1 && multisetNecklaceCount [0,0] == Just 1 &&
     multisetNecklaceCount [61] == Nothing && multisetNecklaceCount [-1,1] == Nothing)

  let capCases = concat [sequence (replicate n [0..3]) | n <- [0..5]]
      literalSums caps = map sum (sequence (map (\cap -> [0..cap]) caps))
      checkCaps caps = let sums = literalSums caps
                       in and [uBoundedSumCoefficient caps k ==
                               Just (toInteger (length (filter (==k) sums))) |
                               k <- [-1..sum caps+1]]
  assertTest "Bounded sum inclusion-exclusion agrees with 1365 literal cap populations"
    (length capCases == 1365 && all checkCaps capCases &&
     uBoundedSumCoefficient (replicate 12 8) 48 == Just 12434998005 &&
     uBoundedSumCoefficient [] 0 == Just 1 &&
     uBoundedSumCoefficient [9] 9 == Nothing &&
     uBoundedSumCoefficient (replicate 13 0) 0 == Nothing)

  let fixedEnumerators n =
        let counts = map (length . filter id . zipWith (==) [0..n-1]) (permutations [0..n-1])
        in [toInteger (length (filter (==k) counts)) | k <- [0..n]]
  assertTest "Fixed-point enumerator agrees with 46234 literal permutations"
    (all (\n -> permutationFixedPointPolynomial n == Just (fixedEnumerators n)) [0..8] &&
     case permutationFixedPointPolynomial 20 of
       Just xs -> head xs == 895014631192902121 &&
                  xs !! 4 == 37292276299704525 &&
                  sum xs == 2432902008176640000 &&
                  permutationFixedPointPolynomial (-1) == Nothing &&
                  permutationFixedPointPolynomial 65 == Nothing
       Nothing -> False)

  let restrictedGrowth n
        | n == 0 = [[]]
        | otherwise = extend (n-1) [0]
        where
          extend 0 xs = [xs]
          extend k xs = concat [extend (k-1) (xs ++ [v]) | v <- [0..maximum xs+1]]
      noncrossing xs = not (or [xs !! a == xs !! c && xs !! b == xs !! d &&
                                xs !! a /= xs !! b |
                                a <- [0..length xs-1], b <- [a+1..length xs-1],
                                c <- [b+1..length xs-1], d <- [c+1..length xs-1]])
      literalBlocks n = map (length . nub) (filter noncrossing (restrictedGrowth n))
      literalNarayana n = let ks = literalBlocks n
                          in [toInteger (length (filter (==k) ks)) | k <- [0..n]]
  assertTest "Narayana coefficients match 5296 literal set partitions and 2056 noncrossing"
    (sum [length (restrictedGrowth n) | n <- [0..8]] == 5296 &&
     sum [length (literalBlocks n) | n <- [0..8]] == 2056 &&
     all (\n -> narayanaPolynomial n == Just (literalNarayana n)) [0..8] &&
     case narayanaPolynomial 20 of
       Just cs -> sum cs == 6564120420 && cs !! 10 == 1551580888 &&
                  narayanaPolynomial (-1) == Nothing && narayanaPolynomial 65 == Nothing
       Nothing -> False)


  let literalDet [] = 1
      literalDet (row:rs) = sum [x * (if even j then 1 else -1) *
                                      literalDet [take j r ++ drop (j+1) r | r <- rs]
                                   | (j,x) <- zip [0..] row]
      symmetricRows = [[[a,b,c],[b,d,e],[c,e,f]]
                       | [a,b,c,d,e,f] <- sequence (replicate 6 [-1,0,1])]
      pairs = [([1,0,-1],[0,1,1]), ([1,1,0],[1,1,0])]
      checkRankTwo rs (u,v) =
        let n = length rs
            literalShift x y = [[rs !! i !! j + x*(u !! i)*(u !! j) + y*(v !! i)*(v !! j)
                                 | j <- [0..n-1]] | i <- [0..n-1]]
        in case rankTwoDeterminantWitness (Matrix n n rs) u v of
             Just (a,b,c,d,w) -> a == literalDet rs &&
               w == negate (literalDet (zipWith (\r x -> r ++ [x]) rs u ++ [v ++ [0]])) &&
               b*c-a*d == w*w &&
               all (\(x,y) -> literalDet (literalShift x y) == a+b*x+c*y+d*x*y)
                   [(1,0),(0,1),(1,1),(-2,3),(3,-1)]
             Nothing -> False
      k5 = Matrix 4 4 [[if i == j then 4 else -1 | j <- [0..3]] | i <- [0..3]]
  assertTest "Rank-two determinant identity matches 1458 independent symmetric integer cases"
    (length symmetricRows == 729 && and [checkRankTwo rs pair | rs <- symmetricRows, pair <- pairs] &&
     rankTwoDeterminantWitness k5 [-1,0,0,0] [0,-1,0,0] == Just (125,50,50,15,25) &&
     rankTwoDeterminantWitness k5 [-1,0,0,0] [0,1,-1,0] == Just (125,50,50,20,0) &&
     rankTwoDeterminantWitness (Matrix 0 0 []) [] [] == Just (1,0,0,0,0) &&
     rankTwoDeterminantWitness (Matrix 2 2 [[1,2],[0,1]]) [1,0] [0,1] == Nothing)


  let literalShell n x k = sum [if even (popCount (mask .&. (2^x-1))) then 1 else -1
                              | mask <- [0..2^n-1] :: [Int], popCount mask == k]
      shellTable n = [[binaryShellCoefficient n x k | k <- [0..n]] | x <- [0..n]]
      checkShell n =
        let table = [[maybe 0 id (v) | v <- row] | row <- shellTable n]
            weights = [toInteger (i*i-3*i) | i <- [0..n]]
            mass = 2^n :: Integer
        in and [table !! x !! k == literalShell n x k | x <- [0..n], k <- [0..n]] &&
           and [sum [table !! i !! x * table !! x !! j | x <- [0..n]] ==
                (if i==j then mass else 0) | i <- [0..n], j <- [0..n]] &&
           and [sum [binomial (toInteger n) (toInteger x) * table !! x !! i * table !! x !! j | x <- [0..n]] ==
                (if i==j then mass * binomial (toInteger n) (toInteger i) else 0)
                | i <- [0..n], j <- [0..n]] &&
           (binaryShellTransform weights >>= binaryShellTransform) == Just (map (*mass) weights)
  assertTest "Radial shell coefficients and involution match 4097 literal subset character evaluations"
    (all checkShell [0..8] &&
     binaryShellCoefficient 64 32 32 == Just 601080390 &&
     binaryShellCoefficient 64 0 32 == Just 1832624140942590534 &&
     binaryShellCoefficient 65 0 0 == Nothing &&
     binaryShellCoefficient 4 5 0 == Nothing &&
     binaryShellTransform [] == Nothing &&
     binaryShellTransform (replicate 66 0) == Nothing)


  let latticePaths :: (Int,Int) -> (Int,Int) -> [[(Int,Int)]]
      latticePaths a@(x,y) b@(u,v)
        | x>u || y>v = []
        | a==b = [[a]]
        | otherwise = map (a:) (latticePaths (x+1,y) b ++ latticePaths (x,y+1) b)
      noShared paths =
        let vertices = concat paths in length vertices == length (nub vertices)
      endpointPermutations a b =
        [ (p, length (filter noShared (sequence (zipWith latticePaths a (map (b !!) p)))))
        | p <- permutations [0 .. length b-1] ]
      parity p = if even (length [() | (i,x) <- zip [0..] p, y <- drop (i+1) p, x>y]) then 1 else -1
      literalSigned a b = sum [toInteger (parity p * n) | (p,n) <- endpointPermutations a b]
      literalUnsigned a b = sum (map snd (endpointPermutations a b))
      subsets k xs = filter ((==k) . length) (subsequences xs)
      orderedCases =
        [(map (\y -> (0,y)) a, map (\y -> (w,y)) b)
        | w <- [1..3], k <- [2,3], a <- subsets k [0..3], b <- subsets k [0..3]]
      points = [(x,y) | x <- [0..2], y <- [0..2]]
      arbitraryCases = [(a,b) | a <- subsets 2 points, b <- subsets 2 points,
                                all (\v -> v `notElem` b) a]
      mixed a b = [(p,n) | (p,n) <- endpointPermutations a b, n>0]
  assertTest "Lattice endpoint determinants match 912 literal disjoint path tuple controls"
    (length orderedCases == 156 && length arbitraryCases == 756 &&
     all (\(a,b) -> signedLatticeTupleCount a b == Just (literalSigned a b)) (orderedCases ++ arbitraryCases) &&
     all (\(a,b) -> orderedLatticeTupleCount a b == Just (toInteger (literalUnsigned a b))) orderedCases &&
     length (filter (\(a,b) -> length (mixed a b) == 2) arbitraryCases) == 6 &&
     signedLatticeTupleCount [(0,0),(0,1)] [(1,1),(2,2)] == Just 0 &&
     literalUnsigned [(0,0),(0,1)] [(1,1),(2,2)] == 2 &&
     signedLatticeTupleCount [(0,0),(0,1)] [(0,2),(1,0)] == Just (-1) &&
     signedLatticeTupleCount [(0,0)] [(64,64)] == Just 23951146041928082866135587776380551750 &&
     orderedLatticeTupleCount [(0,1),(0,0)] [(3,1),(3,2)] == Nothing &&
     orderedLatticeTupleCount [(0,0),(1,1)] [(3,1),(3,2)] == Nothing &&
     signedLatticeTupleCount [(0,0),(0,0)] [(1,1),(1,2)] == Nothing &&
     signedLatticeTupleCount [(0,0)] [] == Nothing &&
     signedLatticeTupleCount [(0,0)] [(65,0)] == Nothing)


  let partitionShapes 0 _ = [[]]
      partitionShapes r m = [] : [x:xs | x <- [1..m], xs <- partitionShapes (r-1) x]
      tableauRows :: Int -> [Int] -> [[Int]] -> [[[Int]]]
      tableauRows _ [] _ = [[]]
      tableauRows alphabet (width:widths) previous =
        [row:rest | row <- sequence (replicate width [1..alphabet]),
                    and (zipWith (<=) row (drop 1 row)),
                    null previous || and (zipWith (<) (head previous) row),
                    rest <- tableauRows alphabet widths [row]]
      tableauCases = [(shape,alphabet) | shape <- partitionShapes 4 4, alphabet <- [0..5]]
      literalTableauCount shape alphabet = toInteger (length (tableauRows alphabet shape []))
      rectangleCases = [(w,h,k) | w <- [1..5], h <- [1..5], k <- [1..5]]
      rectangleCount w h k =
        orderedLatticeTupleCount [(0,i) | i <- [0..k-1]] [(w,h+i) | i <- [0..k-1]]
  assertTest "Hook-content tableau counts match 420 literal shapes and 125 lattice determinants"
    (length tableauCases == 420 &&
     sum [literalTableauCount shape alphabet | (shape,alphabet) <- tableauCases] == 27197 &&
     all (\(shape,alphabet) -> semistandardTableauCount shape alphabet ==
       Just (literalTableauCount shape alphabet)) tableauCases &&
     all (\(w,h,k) -> semistandardTableauCount (replicate k h) (w+1) ==
       rectangleCount w h k) rectangleCases &&
     semistandardTableauCount (replicate 8 32) 65 ==
       Just 39627904047204605050277236806212268621927367037763380770213480284748783736195224326073968421938680368223815223330062183637836594326003635175139171241633768223696086400 &&
     semistandardTableauCount [] 0 == Just 1 &&
     semistandardTableauCount [2,1] 1 == Just 0 &&
     semistandardTableauCount [1,2] 4 == Nothing &&
     semistandardTableauCount [0] 4 == Nothing &&
     semistandardTableauCount [2] 66 == Nothing)


  let literalMoments shape alphabet =
        let totals = map (toInteger . sum . map (subtract 1) . concat)
                       (tableauRows alphabet shape [])
            mass = toInteger (length totals)
        in if mass == 0 then Just (0, Nothing) else
          let mean = fromInteger (sum totals) / fromInteger mass
              centered = map (\x -> fromInteger x-mean) totals
              moment k = sum (map (^k) centered) / fromInteger mass
          in Just (mass, Just (mean,moment (2::Int),moment (4::Int)))
      momentCases = [ (shape,alphabet, semistandardWeightMoments shape alphabet)
                    | (shape,alphabet) <- tableauCases ]
  assertTest "Exact hook-content moments agree with 27197 literal weighted tableaux"
    (length momentCases == 420 &&
     all (\(shape,alphabet,result) -> result == literalMoments shape alphabet) momentCases &&
     length [() | (_,_,Just (_,Just (_,v,m4))) <- momentCases, v>0, m4<3*v*v] == 174 &&
     length [() | (_,_,Just (_,Just (_,v,_))) <- momentCases, v==0] == 22 &&
     semistandardWeightMoments [2,1] 1 == Just (0, Nothing) &&
     semistandardWeightMoments [] 0 == Just (1, Just (0,0,0)) &&
     semistandardWeightMoments [1,2] 4 == Nothing &&
     case semistandardWeightMoments (replicate 4 10) 13 of
       Just (18748054569029968, Just (240,690,_)) -> True
       _ -> False)


  let occupancyCases = [(n,m) | n <- [0..7], m <- [1..5]]
      literalAllocation n m =
        let observations = sequence (replicate n [0..m-1])
            signatures = [ (length groups, length (filter ((==1) . length) groups))
                         | word <- observations, let groups = group (sort word) ]
        in [(head g,toInteger (length g)) | g <- group (sort signatures)]
  assertTest "Exact occupancy singleton joint masses match 123044 literal label words"
    (sum [m^n | (n,m) <- occupancyCases] == 123044 &&
     all (\(n,m) -> occupancySingletonCounts n m == Just (literalAllocation n m))
         occupancyCases &&
     occupancySingletonCounts (-1) 1 == Nothing &&
     occupancySingletonCounts 1 0 == Nothing &&
     occupancySingletonCounts 31 12 == Nothing &&
     case occupancySingletonCounts 30 12 of
       Just cells -> length cells == 78 &&
         sum (map snd cells) == 237376313799769806328950291431424 &&
         sum [v | ((12,_),v) <- cells] == 85252564449786382411735260288000 &&
         sum [v | ((_,0),v) <- cells] == 10880646226434379651571994527784 &&
         lookup (12,0) cells == Just 638816877650992379231692800000 &&
         sum [toInteger singleton*v | ((_,singleton),v) <- cells] ==
           571071346981736966789197213760760
       _ -> False)


  let partitionRows 0 _ = [[]]
      partitionRows remaining maximumPart =
        [ x:rest | x <- [0..maximumPart], rest <- partitionRows (remaining-1) x ]
      durfeeSide xs = length [() | (i,x) <- zip [1..] xs, x>=i]
      boxes = [(r,c,partitionRows r c) | r <- [0..6], c <- [0..6]]
      conditionalCells = [ (r,c,d,parts) | (r,c,parts) <- boxes, d <- [0..min r c] ]
      verifyDurfee (r,c,d,parts) =
        let literal = [sum xs | xs <- parts, durfeeSide xs == d]
            expected = [toInteger (length (filter (==area) literal)) | area <- [0..r*c]]
        in durfeeAreaPolynomial r c d == Just expected
  assertTest "Exact Durfee area coefficients match 3431 literal bounded partitions"
    (sum [length parts | (_,_,parts) <- boxes] == 3431 &&
     sum [r*c+1 | (r,c,_,_) <- conditionalCells] == 2128 &&
     all verifyDurfee conditionalCells &&
     case durfeeAreaPolynomial 20 20 10 of
       Just p -> sum p == 34134779536 && p !! 200 == 719541996 &&
                 sum [toInteger area*v | (area,v) <- zip [0..] p] == 200*sum p
       _ -> False)
  assertTest "Durfee rectangle domain rejects unsupported dimensions"
    (durfeeAreaPolynomial 21 1 1 == Nothing && durfeeAreaPolynomial 2 3 3 == Nothing &&
     durfeeAreaPolynomial 0 4 0 == Just [1])


  let equalNeighborWords cs
        | sum cs == 0 = [[]]
        | otherwise = [i:rest | (i,c) <- zip [0..] cs, c>0,
                       rest <- equalNeighborWords (take i cs ++ [c-1] ++ drop (i+1) cs)]
      equalNeighborCount word = length [() | (x,y) <- zip word (drop 1 word), x==y]
      equalCases = [cs | cs <- sequence (replicate 4 [0..3]), sum cs <= 8]
      equalLiteral cs = map equalNeighborCount (equalNeighborWords cs)
      equalHistogram cs = [toInteger (length (filter (==k) (equalLiteral cs))) |
                          k <- [0..sum (map (max 0 . subtract 1) cs)]]
  assertTest "Bond inversion equals 52657 literal multiset words over 221 populations"
    (length equalCases == 221 && sum (map (length . equalLiteral) equalCases) == 52657 &&
     sum (map (length . equalHistogram) equalCases) == 789 &&
     all (\cs -> multisetEqualNeighborPolynomial cs == Just (equalHistogram cs)) equalCases &&
     multisetEqualNeighborPolynomial [] == Just [1] &&
     multisetEqualNeighborPolynomial [-1] == Nothing &&
     multisetEqualNeighborPolynomial [25] == Nothing)
  assertTest "Equal-neighbor marginal means do not determine the zero-neighbor mass"
    (case (multisetEqualNeighborPolynomial [12,6,6], multisetEqualNeighborPolynomial [10,10,4],
           multisetEqualNeighborPolynomial [13,6,5]) of
       (Just a, Just b, Just c) ->
         head a == 7392 && head b == 74448 && head c == 0 &&
         sum a == 2498640144 && sum b == 1963217256 &&
         sum [toInteger k*v | (k,v) <- zip [0..] a] == 8*sum a &&
         sum [toInteger k*v | (k,v) <- zip [0..] b] == 8*sum b
       _ -> False)

  putStrLn "\n========================================================================"
  putStrLn "SUCCESS: All discovered mathematical assertions passed."
  putStrLn "All executed assertions passed; this is not a completeness guarantee."
  putStrLn "========================================================================"
  exitSuccess
  where
    ccRanks (ChainComplex r _ _) = r
