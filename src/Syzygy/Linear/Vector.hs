{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE DeriveGeneric #-}
{-# LANGUAGE ScopedTypeVariables #-}

module Syzygy.Linear.Vector
  ( Vector(..)
  , SparseVector(..)
  , vecFromList
  , vecToList
  , vecDim
  , vecIndex
  , vecZero
  , vecAdd
  , vecSub
  , vecScale
  , vecDot
  , svecFromList
  , svecToList
  , svecDim
  , svecIndex
  , svecZero
  , svecAdd
  , svecScale
  , svecDot
  , svecToDense
  , denseToSparse
  ) where

import qualified Data.Map.Strict as Map
import GHC.Generics (Generic)

-- | Dense vector of elements with fixed dimension.
data Vector a = Vector
  { vDim      :: !Int
  , vElements :: ![a]
  } deriving (Eq, Generic)

-- | Constructs a dense vector from a list of elements.
vecFromList :: [a] -> Vector a
vecFromList xs = Vector (length xs) xs

-- | Converts a dense vector to a list.
vecToList :: Vector a -> [a]
vecToList (Vector _ xs) = xs

-- | Returns the dimension of the dense vector.
vecDim :: Vector a -> Int
vecDim (Vector d _) = d

-- | 0-indexed element lookup in dense vector.
vecIndex :: Vector a -> Int -> a
vecIndex (Vector d xs) i
  | length xs /= d = error "vecIndex: inconsistent dimension"
  | i < 0 || i >= d = error "vecIndex: index out of bounds"
  | otherwise       = xs !! i

-- | Zero dense vector of dimension d.
vecZero :: Num a => Int -> Vector a
vecZero d
  | d < 0 = error "vecZero: negative dimension"
  | otherwise = Vector d (replicate d 0)

-- | Vector addition: u + v.
vecAdd :: Num a => Vector a -> Vector a -> Vector a
vecAdd (Vector d1 xs) (Vector d2 ys)
  | d1 /= d2 || length xs /= d1 || length ys /= d2 = error "vecAdd: dimensions do not match"
  | otherwise = Vector d1 (zipWith (+) xs ys)

-- | Vector subtraction: u - v.
vecSub :: Num a => Vector a -> Vector a -> Vector a
vecSub (Vector d1 xs) (Vector d2 ys)
  | d1 /= d2 || length xs /= d1 || length ys /= d2 = error "vecSub: dimensions do not match"
  | otherwise = Vector d1 (zipWith (-) xs ys)

-- | Scalar multiplication: c * v.
vecScale :: Num a => a -> Vector a -> Vector a
vecScale c (Vector d xs)
  | length xs /= d = error "vecScale: inconsistent dimension"
  | otherwise = Vector d (map (c *) xs)

-- | Dot product: u . v.
vecDot :: Num a => Vector a -> Vector a -> a
vecDot (Vector d1 xs) (Vector d2 ys)
  | d1 /= d2 || length xs /= d1 || length ys /= d2 = error "vecDot: dimensions do not match"
  | otherwise = sum (zipWith (*) xs ys)

-- | Sparse vector of fixed dimension storing only non-zero entries in a Map.
data SparseVector a = SparseVector
  { svDim     :: !Int
  , svEntries :: !(Map.Map Int a)
  } deriving (Eq, Generic)

-- | Constructs a sparse vector from an association list [(index, value)].
svecFromList :: (Eq a, Num a) => Int -> [(Int, a)] -> SparseVector a
svecFromList d entries
  | d < 0 = error "svecFromList: negative dimension"
  | otherwise =
      let valid = filter (\(idx, _) -> idx >= 0 && idx < d) entries
          -- Map.fromList keeps the last value. Filter zero after resolving
          -- duplicate indices, so a final explicit zero removes an earlier value.
      in SparseVector d (Map.filter (/= 0) (Map.fromList valid))

-- Public record constructors can bypass the fixed-dimension invariant.
-- Extremal key checks avoid traversing every stored element.
validSparse :: SparseVector a -> Bool
validSparse (SparseVector d m) =
  d >= 0 && (Map.null m || (fst (Map.findMin m) >= 0 && fst (Map.findMax m) < d))

-- | Converts a sparse vector to an association list of non-zero entries.
svecToList :: SparseVector a -> [(Int, a)]
svecToList (SparseVector _ m) = Map.toList m

-- | Returns the dimension of the sparse vector.
svecDim :: SparseVector a -> Int
svecDim (SparseVector d _) = d

-- | 0-indexed element lookup in sparse vector. Returns 0 for missing indices.
svecIndex :: Num a => SparseVector a -> Int -> a
svecIndex sv@(SparseVector d m) i
  | not (validSparse sv) = error "svecIndex: inconsistent dimension"
  | i < 0 || i >= d = error "svecIndex: index out of bounds"
  | otherwise       = Map.findWithDefault 0 i m

-- | Zero sparse vector of dimension d.
svecZero :: Int -> SparseVector a
svecZero d
  | d < 0 = error "svecZero: negative dimension"
  | otherwise = SparseVector d Map.empty

-- | Sparse vector addition.
svecAdd :: (Eq a, Num a) => SparseVector a -> SparseVector a -> SparseVector a
svecAdd a@(SparseVector d1 m1) b@(SparseVector d2 m2)
  | not (validSparse a && validSparse b) = error "svecAdd: inconsistent dimension"
  | d1 /= d2  = error "svecAdd: dimensions do not match"
  | otherwise =
      let sumMap = Map.filter (/= 0) (Map.unionWith (+) m1 m2)
      in SparseVector d1 sumMap

-- | Sparse vector scalar scaling.
svecScale :: (Eq a, Num a) => a -> SparseVector a -> SparseVector a
svecScale c sv@(SparseVector d m)
  | not (validSparse sv) = error "svecScale: inconsistent dimension"
  | c == 0 = SparseVector d Map.empty
  | otherwise =
      let scaled = Map.filter (/= 0) (Map.map (c *) m)
      in SparseVector d scaled

-- | Sparse vector dot product.
svecDot :: Num a => SparseVector a -> SparseVector a -> a
svecDot a@(SparseVector d1 m1) b@(SparseVector d2 m2)
  | not (validSparse a && validSparse b) = error "svecDot: inconsistent dimension"
  | d1 /= d2  = error "svecDot: dimensions do not match"
  | otherwise =
      let isect = Map.intersectionWith (*) m1 m2
      in Map.foldl' (+) 0 isect

-- | Converts a sparse vector to a dense vector.
svecToDense :: Num a => SparseVector a -> Vector a
svecToDense sv@(SparseVector d m)
  | not (validSparse sv) = error "svecToDense: inconsistent dimension"
  | otherwise = Vector d [ Map.findWithDefault 0 i m | i <- [0 .. d - 1] ]

-- | Converts a dense vector to a sparse vector.
denseToSparse :: (Eq a, Num a) => Vector a -> SparseVector a
denseToSparse (Vector d xs)
  | length xs /= d = error "denseToSparse: inconsistent dimension"
  | otherwise = svecFromList d (zip [0 .. d - 1] xs)

instance Show a => Show (Vector a) where
  show (Vector _ xs) = "[" ++ unwords (map show xs) ++ "]"

instance Show a => Show (SparseVector a) where
  show (SparseVector d m) =
    "SparseVector(dim=" ++ show d ++ ", " ++ show (Map.toList m) ++ ")"
