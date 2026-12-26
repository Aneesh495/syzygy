{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE DeriveGeneric #-}

module Syzygy.Monomial.Order
  ( MonomialOrder(..)
  , compareMonomial
  , cmpLex
  , cmpDegLex
  , cmpDegRevLex
  , cmpBlock
  , cmpMatrix
  , monomialDegree
  , monomialSupport
  , DivisibilityProfile(..)
  , divisibilityProfile
  ) where

import GHC.Generics (Generic)
import Data.List (foldl', sort, nub)
import qualified Data.Map.Strict as M
import qualified Data.Set as S

-- | Monomial ordering for multivariate polynomials.
-- Satisfies well-ordering and compatibility with polynomial multiplication:
-- u > v implies u * w > v * w for all monomials w.
data MonomialOrder
  = Lex                                       -- ^ Pure Lexicographical order
  | DegLex                                    -- ^ Degree Lexicographical order
  | DegRevLex                                 -- ^ Graded Reverse Lexicographical order (Grevlex)
  | BlockOrder !Int !MonomialOrder !MonomialOrder -- ^ Elimination block order splitting at variable k
  | MatrixOrder ![[Int]]                      -- ^ Weight matrix order by Robbiano's theorem
  deriving (Eq, Show, Read, Generic)

-- | Computes the total degree of an exponent vector sum(alpha_i).
monomialDegree :: [Int] -> Int
monomialDegree = sum

-- | Returns the 0-indexed variable indices that have strictly positive exponents.
monomialSupport :: [Int] -> [Int]
monomialSupport exps = [ idx | (idx, e) <- zip [0 :: Int ..] exps, e > 0 ]

-- | Pure Lexicographical Order:
-- alpha >_lex beta iff the leftmost non-zero entry of alpha - beta is positive.
cmpLex :: [Int] -> [Int] -> Ordering
cmpLex [] [] = EQ
cmpLex [] (y:ys) = if y > 0 then LT else cmpLex [] ys
cmpLex (x:xs) [] = if x > 0 then GT else cmpLex xs []
cmpLex (x:xs) (y:ys) =
  case compare x y of
    EQ -> cmpLex xs ys
    other -> other

-- | Degree Lexicographical Order:
-- Compares total degree first; breaks ties using Lex.
cmpDegLex :: [Int] -> [Int] -> Ordering
cmpDegLex alpha beta =
  case compare (monomialDegree alpha) (monomialDegree beta) of
    EQ -> cmpLex alpha beta
    other -> other

-- | Graded Reverse Lexicographical Order (Grevlex):
-- Compares total degree first. If degrees are equal,
-- alpha >_grevlex beta iff the RIGHTMOST non-zero entry of alpha - beta is NEGATIVE!
-- This is the most computationally efficient order for Groebner bases.
cmpDegRevLex :: [Int] -> [Int] -> Ordering
cmpDegRevLex alpha beta =
  case compare (monomialDegree alpha) (monomialDegree beta) of
    EQ -> revLex (reverse alpha) (reverse beta)
    other -> other
  where
    revLex [] [] = EQ
    revLex [] (y:ys) = if y > 0 then GT else revLex [] ys
    revLex (x:xs) [] = if x > 0 then LT else revLex xs []
    revLex (x:xs) (y:ys) =
      case compare x y of
        EQ -> revLex xs ys
        LT -> GT  -- Note the reversal: smaller entry at the right means larger monomial!
        GT -> LT

-- | Block (Elimination) Order:
-- Splits variables into two blocks: [x_0 .. x_{k-1}] and [x_k .. x_n].
-- First compares the first block using order1; breaks ties with order2 on the second block.
-- Crucial for computing elimination ideals I \cap k[x_k .. x_n].
cmpBlock :: Int -> MonomialOrder -> MonomialOrder -> [Int] -> [Int] -> Ordering
cmpBlock k order1 order2 alpha beta =
  let (alpha1, alpha2) = splitAt k alpha
      (beta1, beta2)   = splitAt k beta
  in case compareMonomial order1 alpha1 beta1 of
       EQ -> compareMonomial order2 alpha2 beta2
       other -> other

-- | Weight Matrix Order:
-- Given an invertible m x n weight matrix M, alpha >_M beta iff M*alpha >_lex M*beta.
cmpMatrix :: [[Int]] -> [Int] -> [Int] -> Ordering
cmpMatrix [] _ _ = EQ
cmpMatrix (row:rows) alpha beta =
  let wA = sum (zipWith (*) row alpha)
      wB = sum (zipWith (*) row beta)
  in case compare wA wB of
       EQ -> cmpMatrix rows alpha beta
       other -> other

-- | Unified dispatcher for comparing two exponent vectors under any MonomialOrder.
compareMonomial :: MonomialOrder -> [Int] -> [Int] -> Ordering
compareMonomial Lex alpha beta = cmpLex alpha beta
compareMonomial DegLex alpha beta = cmpDegLex alpha beta
compareMonomial DegRevLex alpha beta = cmpDegRevLex alpha beta
compareMonomial (BlockOrder k o1 o2) alpha beta = cmpBlock k o1 o2 alpha beta
compareMonomial (MatrixOrder m) alpha beta = cmpMatrix m alpha beta


-- | Width of a finite set of monomials under componentwise divisibility,
-- not under the total algebraic monomial ordering. Equal-degree groups give
-- a lower bound, never a universal equality.
data DivisibilityProfile = DivisibilityProfile
  { divisibilityWidth :: !Int
  , degreeLayerLowerBound :: !Int
  , divisibilityAntichain :: ![[Int]]
  , divisibilityChains :: ![[[Int]]]
  } deriving (Eq, Show)

divisibilityProfile :: [[Int]] -> Maybe DivisibilityProfile
divisibilityProfile input
  | any (any (<0)) input = Nothing
  | any ((/= arity) . length) input = Nothing
  | n > 128 = Nothing
  | otherwise =
      let right = foldl' (\m u -> case fst (augment m u S.empty) of
                                  Just result -> result; Nothing -> m) M.empty ids
          successor = M.fromList [(u,v) | (v,u) <- M.toList right]
          roots = filter (`M.notMember` right) ids
          chain u = u : maybe [] chain (M.lookup u successor)
          chains = map (map (values !!) . chain) roots
          starts = [(False,u) | u <- ids, M.notMember u successor]
          visit [] seen = seen
          visit (node@(side,u):pending) seen
            | S.member node seen = visit pending seen
            | otherwise =
                let next = if side then maybe [] (\v -> [(False,v)]) (M.lookup u right)
                           else [(True,v) | v <- neighbors u, M.lookup u successor /= Just v]
                in visit (next ++ pending) (S.insert node seen)
          reached = visit starts S.empty
          anti = [values !! i | i <- ids, S.member (False,i) reached, S.notMember (True,i) reached]
          width = n - M.size right
          layers = M.fromListWith (+) [(sum (map toInteger v), 1::Int) | v <- values]
          lower = maximum (0 : M.elems layers)
      in if length anti == width && length chains == width
         then Just (DivisibilityProfile width lower anti chains) else Nothing
  where
    values = sort (nub input)
    n = length values
    ids = [0..n-1]
    arity = case input of [] -> 0; (x:_) -> length x
    below a b = a /= b && and (zipWith (<=) a b)
    neighbors u = [v | v <- ids, below (values !! u) (values !! v)]
    augment m u seen = try (neighbors u) seen
      where
        try [] vis = (Nothing,vis)
        try (v:vs) vis
          | S.member v vis = try vs vis
          | otherwise =
              let vis' = S.insert v vis
              in case M.lookup v m of
                   Nothing -> (Just (M.insert v u m),vis')
                   Just old -> case augment m old vis' of
                     (Just result,visited) -> (Just (M.insert v u result),visited)
                     (Nothing,visited) -> try vs visited
