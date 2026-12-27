{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE DeriveGeneric #-}

module Syzygy.Core.Rational
  ( Rat(..)
  , rat
  , numerator
  , denominator
  , recipRat
  , approximate
  , continuedFraction
  , fromContinuedFraction
  , convergents
  , toDecimalString
  , mediant
  , powRat
  , floorRat
  , ceilingRat
  , isZeroRat
  , isOneRat
  , PairMoments
  , pairMoments
  , mergePairMoments
  , pairMomentCount
  , pairMeanSquaredDifference
  , pairCenteredCovariance
  , pairDifferenceVariance
  , fixedCardinalityJointCounts
  , boundedMomentClasses
  , momentMonicPrefix
  , finiteMajorizationProfile
  , subsetMobius
  , subsetZeta
  , fareySequence
  , occupancySingletonCounts
  ) where

import GHC.Generics (Generic)
import Data.List (foldl', sort)
import qualified Data.Ratio as R
import Syzygy.Core.BigInt (extendedGCD, binomial)
import qualified Data.Map.Strict as M

-- | Exact arbitrary precision rational number representing numerator / denominator
-- where denominator > 0 and gcd(numerator, denominator) == 1.
data Rat = Rat {-# UNPACK #-} !Integer {-# UNPACK #-} !Integer
  deriving (Eq, Generic)

-- | Smart constructor for Rat enforcing canonical representation:
-- positive denominator and coprime numerator and denominator.
rat :: Integer -> Integer -> Rat
rat _ 0 = error "rat: division by zero denominator"
rat n d
  | d < 0     = rat (-n) (-d)
  | n == 0    = Rat 0 1
  | otherwise =
      let (g, _, _) = extendedGCD (abs n) d
      in Rat (n `div` g) (d `div` g)

-- | Extracts the numerator.
numerator :: Rat -> Integer
numerator (Rat n _) = n

-- | Extracts the denominator (always > 0).
denominator :: Rat -> Integer
denominator (Rat _ d) = d

-- | Exact reciprocal of a rational number.
recipRat :: Rat -> Rat
recipRat (Rat 0 _) = error "recipRat: division by zero"
recipRat (Rat n d)
  | n < 0     = Rat (-d) (-n)
  | otherwise = Rat d n

-- | Exact integer power of a rational number.
powRat :: Rat -> Integer -> Rat
powRat _ 0 = Rat 1 1
powRat (Rat 0 _) p
  | p > 0     = Rat 0 1
  | otherwise = error "powRat: division by zero"
powRat (Rat n d) p
  | p < 0     = powRat (recipRat (Rat n d)) (-p)
  | otherwise = Rat (n ^ p) (d ^ p)

-- | Tests if a rational number is zero.
isZeroRat :: Rat -> Bool
isZeroRat (Rat 0 _) = True
isZeroRat _         = False

-- | Tests if a rational number is one.
isOneRat :: Rat -> Bool
isOneRat (Rat 1 1) = True
isOneRat _         = False

-- | Computes the floor of a rational number.
floorRat :: Rat -> Integer
floorRat (Rat n d) = n `div` d

-- | Computes the ceiling of a rational number.
ceilingRat :: Rat -> Integer
ceilingRat (Rat n d) =
  let (q, r) = n `divMod` d
  in if r == 0 then q else q + 1

-- | Mediant of two rational numbers: (n1 + n2) / (d1 + d2).
mediant :: Rat -> Rat -> Rat
mediant (Rat n1 d1) (Rat n2 d2) = rat (n1 + n2) (d1 + d2)

-- | Computes the exact finite continued fraction expansion of a rational number:
-- [a0; a1, a2, ..., an].
continuedFraction :: Rat -> [Integer]
continuedFraction (Rat n d) = go n d
  where
    go _ 0 = []
    go num den =
      let (q, r) = num `divMod` den
      in q : go den r

-- | Reconstructs a rational number from its continued fraction coefficients.
fromContinuedFraction :: [Integer] -> Rat
fromContinuedFraction [] = Rat 0 1
fromContinuedFraction [a0] = Rat a0 1
fromContinuedFraction (a0:as) =
  Rat a0 1 + recipRat (fromContinuedFraction as)

-- | Computes the list of successive rational convergents p_k / q_k
-- from a continued fraction expansion.
convergents :: [Integer] -> [Rat]
convergents [] = []
convergents (a0:as) = go as (Rat a0 1) (Rat 1 0)
  where
    go [] curr _ = [curr]
    go (x:xs) (Rat p1 q1) (Rat p0 q0) =
      let p2 = x * p1 + p0
          q2 = x * q1 + q0
          nextConv = Rat p2 q2
      in (Rat p1 q1) : go xs nextConv (Rat p1 q1)

-- | Computes the best rational approximation to r with denominator bounded by maxDen
-- using convergents and the last admissible intermediate convergent.
-- Equal errors prefer the smaller denominator, then the smaller value.
approximate :: Integer -> Rat -> Rat
approximate maxDen r@(Rat _ d)
  | maxDen <= 0 = error "approximate: maxDen must be positive"
  | d <= maxDen = r
  | otherwise   = go 0 1 1 0 (continuedFraction r)
  where
    go p0 q0 p1 q1 (a:as)
      | q0 + a * q1 <= maxDen =
          go p1 q1 (p0 + a * p1) (q0 + a * q1) as
      | otherwise =
          let k = (maxDen - q0) `div` q1
              boundary = rat (p0 + k * p1) (q0 + k * q1)
              convergent = rat p1 q1
              key x = (abs (x - r), denominator x, x)
          in if key boundary < key convergent then boundary else convergent
    go _ _ p1 q1 [] = rat p1 q1

-- | Formats a rational number as a decimal string up to a specified number of digits.
toDecimalString :: Int -> Rat -> String
toDecimalString precision (Rat n d)
  | d == 1    = show n
  | otherwise =
      let (intPart, remPart) = abs n `divMod` d
          sign = if n < 0 then "-" else ""
          go k _ | k <= 0 = ""
          go !k !currRem =
            let (digit, nextRem) = (currRem * 10) `divMod` d
            in show digit ++ go (k - 1) nextRem
          fracPart = go precision remPart
      in sign ++ show intPart ++ (if precision > 0 then "." ++ fracPart else "")

instance Ord Rat where
  compare (Rat n1 d1) (Rat n2 d2) = compare (n1 * d2) (n2 * d1)

instance Show Rat where
  show (Rat n 1) = show n
  show (Rat n d) = show n ++ "/" ++ show d

instance Num Rat where
  (Rat n1 d1) + (Rat n2 d2)
    | d1 == d2  = rat (n1 + n2) d1
    | otherwise = rat (n1 * d2 + n2 * d1) (d1 * d2)

  (Rat n1 d1) - (Rat n2 d2)
    | d1 == d2  = rat (n1 - n2) d1
    | otherwise = rat (n1 * d2 - n2 * d1) (d1 * d2)

  (Rat n1 d1) * (Rat n2 d2) = rat (n1 * n2) (d1 * d2)

  negate (Rat n d) = Rat (-n) d

  abs (Rat n d) = Rat (abs n) d

  signum (Rat n _)
    | n > 0     = Rat 1 1
    | n < 0     = Rat (-1) 1
    | otherwise = Rat 0 1

  fromInteger n = Rat n 1

instance Fractional Rat where
  fromRational r =
    rat (R.numerator r) (R.denominator r)

  (Rat n1 d1) / (Rat n2 d2)
    | n2 == 0   = error "division by zero Rat"
    | otherwise = rat (n1 * d2) (d1 * n2)

  recip = recipRat

instance Real Rat where
  toRational (Rat n d) = n R.% d

instance RealFrac Rat where
  properFraction (Rat n d) =
    let (q, r) = n `quotRem` d
    in (fromInteger q, Rat r d)


-- | Exact sufficient statistics for finite abstract pairs (x,y). The
-- constructor is private: a summary can only be built or merged from samples.
data PairMoments = PairMoments !Integer !Rat !Rat !Rat !Rat !Rat
  deriving (Eq, Show)

pairMoments :: [(Rat, Rat)] -> PairMoments
pairMoments = foldl' step (PairMoments 0 0 0 0 0 0)
  where
    step (PairMoments n sx sy sxx sxy syy) (x,y) =
      PairMoments (n+1) (sx+x) (sy+y) (sxx+x*x) (sxy+x*y) (syy+y*y)

-- | Merge disjoint finite batches with no reconstruction or rounding.
mergePairMoments :: PairMoments -> PairMoments -> PairMoments
mergePairMoments (PairMoments n x y xx xy yy) (PairMoments m a b aa ab bb) =
  PairMoments (n+m) (x+a) (y+b) (xx+aa) (xy+ab) (yy+bb)

pairMomentCount :: PairMoments -> Integer
pairMomentCount (PairMoments n _ _ _ _ _) = n

pairMeanSquaredDifference :: PairMoments -> Maybe Rat
pairMeanSquaredDifference (PairMoments 0 _ _ _ _ _) = Nothing
pairMeanSquaredDifference (PairMoments n _ _ xx xy yy) =
  Just ((xx - 2*xy + yy) / fromInteger n)

pairCenteredCovariance :: PairMoments -> Maybe Rat
pairCenteredCovariance (PairMoments 0 _ _ _ _ _) = Nothing
pairCenteredCovariance (PairMoments n x y _ xy _) =
  let k = fromInteger n in Just (xy/k - (x/k)*(y/k))

-- | Population variance of x-y; the signed cross term is essential.
pairDifferenceVariance :: PairMoments -> Maybe Rat
pairDifferenceVariance (PairMoments 0 _ _ _ _ _) = Nothing
pairDifferenceVariance (PairMoments n x y xx xy yy) =
  let k = fromInteger n in Just ((xx - 2*xy + yy)/k - ((x-y)/k)^2)

-- | Exact joint coefficient table for two labelled subsets in a uniformly
-- chosen binary vector of length n with exactly k ones. Partition the labels
-- into shared, A-only, B-only, and outside; each occupancy tuple has the
-- product of four binomial multiplicities. Bounded synthetic algebra only.
fixedCardinalityJointCounts :: Integer -> Integer -> Integer -> Integer -> Integer
                            -> Maybe [((Integer,Integer),Integer)]
fixedCardinalityJointCounts n k a b c
  | n < 0 || n > 64 || k < 0 || k > n || a < 0 || a > n
      || b < 0 || b > n || c < max 0 (a+b-n) || c > min a b = Nothing
  | otherwise = Just . M.toAscList . M.fromListWith (+) $
      [ ((shared+x,shared+y),binomial c shared * binomial onlyA x *
            binomial onlyB y * binomial outside z)
      | shared <- [0..min c k]
      , x <- [0..min onlyA (k-shared)]
      , y <- [0..min onlyB (k-shared-x)]
      , let z = k-shared-x-y
      , z <= outside ]
  where
    onlyA = a-c
    onlyB = b-c
    outside = n-a-b+c


-- | Count distinct sorted multisets in each exact power-sum class over
-- {-3,...,3}. This finite study counts histograms, not labeled sequences;
-- no claim about identifiability outside the specified bounded domain.
boundedMomentClasses :: Int -> Int -> Maybe [([Integer], Integer)]
boundedMomentClasses n order
  | n < 0 || n > 7 || order < 1 || order > 4 = Nothing
  | otherwise = Just (M.toAscList (M.fromListWith (+)
      [(signature counts, 1) | counts <- compositions n 7]))
  where
    compositions total 1 = [[total]]
    compositions total k =
      [x : rest | x <- [0..total], rest <- compositions (total-x) (k-1)]
    signature counts =
      [sum [toInteger c * x^k | (c,x) <- zip counts [-3..3]]
       | k <- [1..order]]


-- | Recover the leading coefficients of a monic polynomial from the supplied
-- exact power sums using Newton identities. With n sums for n integer roots
-- this determines every coefficient. A shorter prefix is not a root certificate.
-- Non-integral coefficients disprove an integer monic root multiset.
momentMonicPrefix :: [Integer] -> Maybe [Integer]
momentMonicPrefix sums
  | length sums > 16 = Nothing
  | otherwise = go 1 [1]
  where
    go k coefficients
      | k > length sums = Just coefficients
      | otherwise =
          let numeratorK = negate (sum [coefficients !! (k-i) * sums !! (i-1) | i <- [1..k]])
              (q,r) = numeratorK `quotRem` toInteger k
          in if r /= 0 then Nothing else go (k+1) (coefficients ++ [q])


-- | Differences of descending top-k sums for equal-size, equal-mass
-- abstract rational vectors. All nonnegative means the first majorizes
-- the second; mixed signs are an explicit incomparability witness.
-- Nothing represents a mismatch in domain, not a comparison result.
finiteMajorizationProfile :: [Rat] -> [Rat] -> Maybe [Rat]
finiteMajorizationProfile a b
  | null a || length a /= length b || length a > 32 || sum a /= sum b = Nothing
  | otherwise = Just (zipWith (-) (scanl1 (+) (reverse (sort a)))
                                    (scanl1 (+) (reverse (sort b))))


-- | Exact Boolean-lattice transform of a vector indexed by subset masks.
-- Recursively split the highest bit; lower and upper halves are independent
-- until one coordinate butterfly. O(n * 2^n) arithmetic operations.
subsetTransform :: Bool -> Int -> [Integer] -> Maybe [Integer]
subsetTransform inverse n values
  | n < 0 || n > 10 || length values /= 2^n = Nothing
  | otherwise = Just (go n values)
  where
    go 0 xs = xs
    go k xs =
      let (lo,hi) = splitAt (2^(k-1)) xs
          a = go (k-1) lo
          b = go (k-1) hi
          combine x y = if inverse then y-x else y+x
      in a ++ zipWith combine a b

subsetMobius :: Int -> [Integer] -> Maybe [Integer]
subsetMobius = subsetTransform True

subsetZeta :: Int -> [Integer] -> Maybe [Integer]
subsetZeta = subsetTransform False


-- | Sorted reduced rational coordinates in [0,1] with denominator <= n.
-- Unit cross-determinant neighbors admit a two-state recurrence; no
-- candidate sorting or reduction is needed after the initial pair.
fareySequence :: Integer -> Maybe [Rat]
fareySequence n
  | n < 1 || n > 256 = Nothing
  | otherwise = Just (Rat 0 1 : go 0 1 1 n)
  where
    go a b c d
      | c == d = [Rat c d]
      | otherwise =
          let k = (n+b) `div` d
          in Rat c d : go c d (k*c-a) (k*d-b)


-- | Exact joint masses for occupied categories and singleton categories
-- in a finite artificial word of n labelled positions over m labels.
-- Adding one position chooses an empty label, singleton label, or already
-- multiply occupied label; these have multiplicities m-k, s, and k-s.
-- No empirical sample, inference, or independence assumption.
occupancySingletonCounts :: Int -> Int -> Maybe [((Int,Int),Integer)]
occupancySingletonCounts n m
  | n < 0 || n > 30 || m < 1 || m > 12 = Nothing
  | otherwise = Just . M.toAscList $
      foldl' (\table _ -> step table) (M.singleton (0,0) 1) [1..n]
  where
    step table = M.fromListWith (+)
      [ ((nextK,nextS),mass * toInteger choices)
      | ((k,s),mass) <- M.toList table
      , (nextK,nextS,choices) <- [(k+1,s+1,m-k),(k,s-1,s),(k,s,k-s)]
      , choices > 0 ]
