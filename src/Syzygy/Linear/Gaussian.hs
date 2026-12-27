{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE ScopedTypeVariables #-}

module Syzygy.Linear.Gaussian
  ( rref
  , ref
  , matRank
  , matInverse
  , solveLinearSystem
  , nullSpace
  , columnSpace
  , bareissDeterminant
  , RankMinorWitness(..)
  , MinorRankProfile(..)
  , minorRankProfile
  , rankTwoDeterminantWitness
  , signedLatticeTupleCount
  , orderedLatticeTupleCount
  ) where

import Data.List (nub, sort)
import Syzygy.Core.BigInt (binomial)
import Syzygy.Linear.Matrix
  ( Matrix(..)
  , matRows
  , matCols
  , matGet
  , matIdentity
  , swapRows
  , scaleRow
  , addRowMultiple
  )
import Syzygy.Linear.Vector (Vector(..), vecFromList)

-- | Computes the row echelon form (REF) of an m x n matrix over a field.
ref :: forall a. (Eq a, Fractional a) => Matrix a -> Matrix a
ref initialMat = go 0 0 initialMat
  where
    numR = matRows initialMat
    numC = matCols initialMat

    go !r !c mat
      | r >= numR || c >= numC = mat
      | otherwise =
          -- Find pivot row in column c at or below row r
          case findPivot r c mat of
            Nothing -> go r (c + 1) mat
            Just pivotR ->
              let matSwapped = if pivotR /= r then swapRows r pivotR mat else mat
                  pivotVal = matGet matSwapped r c
                  matScaled = scaleRow r (recip pivotVal) matSwapped
                  matElim = eliminateBelow r c matScaled
              in go (r + 1) (c + 1) matElim

    findPivot r c mat =
      let candidates = [ (i, matGet mat i c) | i <- [r .. numR - 1] ]
      in case filter (\(_, val) -> val /= 0) candidates of
           ((pIdx, _):_) -> Just pIdx
           []            -> Nothing

    eliminateBelow r c mat =
      foldl (\acc i ->
               let lead = matGet acc i c
               in if lead == 0
                  then acc
                  else addRowMultiple i r (-lead) acc
            ) mat [r + 1 .. numR - 1]

-- | Computes the reduced row echelon form (RREF) of an m x n matrix over a field
-- using Gauss-Jordan elimination with row pivoting.
rref :: forall a. (Eq a, Fractional a) => Matrix a -> Matrix a
rref initialMat =
  let refMat = ref initialMat
  in backSubstitute (matRows refMat - 1) refMat
  where
    numC = matCols initialMat

    backSubstitute !r mat
      | r < 0 = mat
      | otherwise =
          case findLeadingCol r mat of
            Nothing -> backSubstitute (r - 1) mat
            Just c ->
              let matElimAbove = foldl (\acc i ->
                                         let lead = matGet acc i c
                                         in if lead == 0
                                            then acc
                                            else addRowMultiple i r (-lead) acc
                                       ) mat [0 .. r - 1]
              in backSubstitute (r - 1) matElimAbove

    findLeadingCol r mat =
      let cols = [ (c, matGet mat r c) | c <- [0 .. numC - 1] ]
      in case filter (\(_, val) -> val /= 0) cols of
           ((c, _):_) -> Just c
           []         -> Nothing

-- | Computes the rank of a matrix (number of non-zero rows in RREF).
matRank :: (Eq a, Fractional a) => Matrix a -> Int
matRank mat =
  let rrefMat = rref mat
      nonZeroRows = filter (any (/= 0)) (mData rrefMat)
  in length nonZeroRows

-- | Computes the inverse of a square matrix A via Gauss-Jordan elimination on [A | I].
-- Returns Just A^{-1} if invertible, or Nothing if singular.
matInverse :: forall a. (Eq a, Fractional a) => Matrix a -> Maybe (Matrix a)
matInverse mat
  | numR /= numC = Nothing
  | otherwise =
      let ident = matIdentity numR
          augmented = Matrix numR (2 * numC) [ rA ++ rI | (rA, rI) <- zip (mData mat) (mData ident) ]
          reduced = rref augmented
          leftPart = [ take numC row | row <- mData reduced ]
          rightPart = [ drop numC row | row <- mData reduced ]
      in if leftPart == mData ident
         then Just (Matrix numR numC rightPart)
         else Nothing
  where
    numR = matRows mat
    numC = matCols mat

-- | Solves the linear system A * x = b over a field.
-- Returns Just x if a unique solution exists, or Nothing if inconsistent / underdetermined.
solveLinearSystem :: (Eq a, Fractional a) => Matrix a -> Vector a -> Maybe (Vector a)
solveLinearSystem a b
  | matRows a /= length (vElements b) = Nothing
  | otherwise =
      let aug = Matrix (matRows a) (matCols a + 1)
                  [ row ++ [val] | (row, val) <- zip (mData a) (vElements b) ]
          red = rref aug
          r = matRank a
          augR = length (filter (any (/= 0)) (mData red))
      in if r /= augR
         then Nothing  -- Inconsistent system
         else if r < matCols a
         then Nothing  -- Infinitely many solutions (not unique)
         else
           let sol = [ last row | row <- take (matCols a) (mData red) ]
           in Just (vecFromList sol)

-- | Computes a basis for the nullspace (kernel) of matrix A:
-- { x | A * x = 0 }.
nullSpace :: forall a. (Eq a, Fractional a) => Matrix a -> [Vector a]
nullSpace mat =
  let red = rref mat
      numC = matCols mat
      pivotCols = [ findPivotCol r | r <- mData red, any (/= 0) r ]
      freeCols = [ c | c <- [0 .. numC - 1], c `notElem` pivotCols ]
  in [ makeKernelVector freeC red pivotCols numC | freeC <- freeCols ]
  where
    findPivotCol row =
      let nonZeros = [ idx | (idx, val) <- zip [0 ..] row, val /= 0 ]
      in case nonZeros of
           (nz:_) -> nz
           []     -> -1

    makeKernelVector freeC red pivotCols numC =
      let vecEntries = [ computeEntry i | i <- [0 .. numC - 1] ]
          computeEntry i
            | i == freeC = 1
            | i `elem` pivotCols =
                case [ - (row !! freeC) | row <- mData red, findPivotCol row == i ] of
                  (val:_) -> val
                  []      -> 0
            | otherwise = 0
      in vecFromList vecEntries

-- | Computes a basis for the column space (image) of matrix A:
-- extracts the columns corresponding to the pivot columns in RREF.
columnSpace :: (Eq a, Fractional a) => Matrix a -> [Vector a]
columnSpace mat =
  let red = rref mat
      pivotCols = [ findPivotCol row | row <- mData red, any (/= 0) row ]
  in [ vecFromList [ matGet mat i c | i <- [0 .. matRows mat - 1] ] | c <- pivotCols ]
  where
    findPivotCol row =
      let nonZeros = [ idx | (idx, val) <- zip [0 ..] row, val /= 0 ]
      in case nonZeros of
           (nz:_) -> nz
           []     -> -1

-- | Fraction-free Bareiss algorithm for computing the determinant of an n x n matrix
-- over any integral domain without fraction swell in O(n^3) time.
-- All divisions in the Bareiss recursion are guaranteed to have remainder zero!
bareissDeterminant :: forall a. (Eq a, Integral a) => Matrix a -> a
bareissDeterminant mat
  | numR /= numC = error "bareissDeterminant: matrix must be square"
  | numR == 0 = 1
  | numR == 1 = matGet mat 0 0
  | otherwise = go 0 1 (mData mat) 1
  where
    numR = matRows mat
    numC = matCols mat

    go !k !signVal rows !prevPivot
      | k >= numR - 1 =
          signVal * ((rows !! (numR - 1)) !! (numC - 1))
      | otherwise =
          -- Find pivot in column k at or below row k
          case [ i | i <- [k .. numR - 1], (rows !! i) !! k /= 0 ] of
            [] -> 0  -- Singular matrix: determinant is 0
            (pivotI:_) ->
              let (newRows, newSign) = if pivotI /= k
                                       then (swapList k pivotI rows, -signVal)
                                       else (rows, signVal)
                  p = (newRows !! k) !! k
                  elimRow i =
                    let rowI = newRows !! i
                        rowK = newRows !! k
                        valIK = rowI !! k
                    in [ if j < k + 1
                         then 0
                         else ((rowI !! j) * p - (rowK !! j) * valIK) `quot` prevPivot
                       | j <- [0 .. numC - 1]
                       ]
                  nextRows = take (k + 1) newRows ++ [ elimRow i | i <- [k + 1 .. numR - 1] ]
              in go (k + 1) newSign nextRows p

    swapList i j xs
      | i == j = xs
      | otherwise =
          let elemI = xs !! i
              elemJ = xs !! j
          in [ if k == i then elemJ else if k == j then elemI else x | (k, x) <- zip [0 ..] xs ]

-- | Nonzero square minor of a bounded integer matrix. A nonzero residue
-- proves a nonzero integer determinant, but a zero residue is inconclusive.
data RankMinorWitness = RankMinorWitness
  { minorRows :: ![Int]
  , minorColumns :: ![Int]
  , minorDeterminant :: !Integer
  } deriving (Eq, Show)

data MinorRankProfile = MinorRankProfile
  { rationalMinorRank :: !Int
  , exactMinorWitness :: !(Maybe RankMinorWitness)
  , primeMinorRanks :: ![(Integer, Int, Maybe RankMinorWitness)]
  } deriving (Eq, Show)

-- | Enumerate minors in descending size, with exact Bareiss determinants.
-- Intended for small abstract integer matrices only. Fixed prime controls
-- illustrate rank loss under reduction, not infer exact rank from residues.
minorRankProfile :: Matrix Integer -> Maybe MinorRankProfile
minorRankProfile mat
  | r < 0 || c < 0 || r > 4 || c > 4 ||
      length (mData mat) /= r || any ((/= c) . length) (mData mat) = Nothing
  | otherwise =
      let minors =
            [ RankMinorWitness rs cs
                (bareissDeterminant (Matrix k k [[matGet mat i j | j <- cs] | i <- rs]))
            | k <- reverse [1..min r c], rs <- choices k [0..r-1], cs <- choices k [0..c-1]]
          first predicate = case filter (predicate . minorDeterminant) minors of
            x:_ -> Just x
            [] -> Nothing
          rankOf = maybe 0 (length . minorRows)
          exact = first (/= 0)
          primeProfile p = let witness = first (\x -> x `mod` p /= 0)
                           in (p, rankOf witness, witness)
      in Just (MinorRankProfile (rankOf exact) exact (map primeProfile [2,3,5]))
  where
    r = matRows mat
    c = matCols mat
    choices 0 _ = [[]]
    choices _ [] = []
    choices k (x:xs) = map (x:) (choices (k-1) xs) ++ choices k xs


-- | For a finite symmetric integer A and column vectors u,v, the determinant
-- of A + x*u*u^T + y*v*v^T equals a + b*x + c*y + d*x*y.
-- The returned signed bordered determinant w witnesses b*c-a*d = w^2.
-- No invertibility or positive definiteness assumption is required.
rankTwoDeterminantWitness :: Matrix Integer -> [Integer] -> [Integer]
                          -> Maybe (Integer,Integer,Integer,Integer,Integer)
rankTwoDeterminantWitness (Matrix n m rows) u v
  | n < 0 || n > 8 || n /= m || length rows /= n ||
    any ((/=n) . length) rows || length u /= n || length v /= n = Nothing
  | or [rows !! i !! j /= rows !! j !! i | i <- [0..n-1], j <- [0..n-1]] = Nothing
  | otherwise = Just (a,b,c,d,w)
  where
    det rs = bareissDeterminant (Matrix n n rs)
    shifted x y = [[rows !! i !! j + x*(u !! i)*(u !! j) + y*(v !! i)*(v !! j)
                    | j <- [0..n-1]] | i <- [0..n-1]]
    a = det rows
    b = det (shifted 1 0) - a
    c = det (shifted 0 1) - a
    d = det (shifted 1 1) - a - b - c
    w = negate (bareissDeterminant (Matrix (n+1) (n+1)
         (zipWith (\row x -> row ++ [x]) rows u ++ [v ++ [0]])))

-- | Signed count of vertex-disjoint monotone paths between finite abstract
-- lattice endpoints. Intersecting families cancel by exchanging tails.
-- This is NOT the unsigned count for arbitrary endpoint order; opposite
-- permutations can cancel even when disjoint families exist.
signedLatticeTupleCount :: [(Int, Int)] -> [(Int, Int)] -> Maybe Integer
signedLatticeTupleCount starts ends
  | length starts /= length ends || length starts > 8 = Nothing
  | length (nub starts) /= length starts || length (nub ends) /= length ends = Nothing
  | not (all bounded (starts ++ ends)) = Nothing
  | otherwise = Just (bareissDeterminant (Matrix n n [[paths a b | b <- ends] | a <- starts]))
  where
    n = length starts
    bounded (x,y) = x >= 0 && x <= 64 && y >= 0 && y <= 64
    paths (x,y) (u,v)
      | u < x || v < y = 0
      | otherwise = binomial (toInteger (u-x+v-y)) (toInteger (u-x))

-- | With distinct ascending endpoints on two vertical boundaries, only
-- the identity permutation can be disjoint. The signed count is then
-- exactly the unsigned count. Reject unsorted or mixed-boundary inputs.
orderedLatticeTupleCount :: [(Int, Int)] -> [(Int, Int)] -> Maybe Integer
orderedLatticeTupleCount [] [] = Just 1
orderedLatticeTupleCount starts@((left,_):_) ends@((right,_):_)
  | left >= right || not (onBoundary left starts && onBoundary right ends) = Nothing
  | otherwise = signedLatticeTupleCount starts ends
  where
    onBoundary x es = all ((== x) . fst) es && map snd es == sort (map snd es)
orderedLatticeTupleCount _ _ = Nothing
