{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE DeriveGeneric #-}
{-# LANGUAGE ScopedTypeVariables #-}

module Syzygy.Linear.SmithNormalForm
  ( SNF(..)
  , smithNormalForm
  , invariantFactors
  , abelianGroupStructure
  , verifySNF
  , SNFVerificationError(..)
  , verifySNFDetailed
  , swapCols
  , scaleCol
  , addColMultiple
  ) where

import GHC.Generics (Generic)
import Syzygy.Linear.Gaussian (bareissDeterminant)
import Syzygy.Linear.Matrix
  ( Matrix(..)
  , matRows
  , matCols
  , matGet
  , matIdentity
  , matMul
  , swapRows
  , scaleRow
  , addRowMultiple
  )

-- | Result of Smith Normal Form decomposition: U * A * V = D
-- where D is diagonal with d_1 | d_2 | ... | d_r, and U, V are unimodular.
data SNF a = SNF
  { snfD :: !(Matrix a)  -- ^ Diagonal matrix of invariant factors
  , snfU :: !(Matrix a)  -- ^ Unimodular row transformation matrix
  , snfV :: !(Matrix a)  -- ^ Unimodular column transformation matrix
  } deriving (Eq, Show, Generic)

-- | Extracts the non-zero invariant factors d_1, ..., d_r from the SNF diagonal.
invariantFactors :: SNF Integer -> [Integer]
invariantFactors (SNF d _ _) =
  let r = min (matRows d) (matCols d)
      diags = [ abs (matGet d i i) | i <- [0 .. r - 1] ]
  in filter (/= 0) diags

-- | Computes the abstract finitely generated abelian group decomposition:
-- coker(A) = Z^betti + Z_{t_1} + ... + Z_{t_k}.
-- Returns (freeRank, torsionCoefficients).
abelianGroupStructure :: SNF Integer -> (Int, [Integer])
abelianGroupStructure snf =
  let invs = invariantFactors snf
      torsion = filter (> 1) invs
      rank = length invs
      freeRank = max 0 (matRows (snfD snf) - rank)
  in (freeRank, torsion)

-- | Elementary column operations on a matrix (acting by post-multiplication).
swapCols :: Int -> Int -> Matrix a -> Matrix a
swapCols j1 j2 (Matrix r cols rows)
  | j1 < 0 || j1 >= cols || j2 < 0 || j2 >= cols = error "swapCols: index out of bounds"
  | j1 == j2 = Matrix r cols rows
  | otherwise =
      let swapRow rList =
            let v1 = rList !! j1
                v2 = rList !! j2
            in [ if k == j1 then v2 else if k == j2 then v1 else v
               | (k, v) <- zip [0 .. cols - 1] rList
               ]
      in Matrix r cols (map swapRow rows)

scaleCol :: Num a => Int -> a -> Matrix a -> Matrix a
scaleCol j c (Matrix r cols rows)
  | j < 0 || j >= cols = error "scaleCol: index out of bounds"
  | otherwise =
      let scaleR rList =
            [ if k == j then c * v else v | (k, v) <- zip [0 .. cols - 1] rList ]
      in Matrix r cols (map scaleR rows)

addColMultiple :: Num a => Int -> Int -> a -> Matrix a -> Matrix a
addColMultiple target source lambda (Matrix r cols rows)
  | target < 0 || target >= cols || source < 0 || source >= cols =
      error "addColMultiple: index out of bounds"
  | otherwise =
      let addR rList =
            let sVal = rList !! source
            in [ if k == target then v + lambda * sVal else v
               | (k, v) <- zip [0 .. cols - 1] rList
               ]
      in Matrix r cols (map addR rows)

-- | Computes the exact Smith Normal Form of an integer matrix A: U * A * V = D
-- where D is diagonal, U and V are unimodular, and d_1 | d_2 | ... | d_r.
smithNormalForm :: forall a. (Eq a, Integral a) => Matrix a -> SNF a
smithNormalForm (Matrix r c rows)
  | r < 0 || c < 0 || length rows /= r || any ((/= c) . length) rows =
      error "smithNormalForm: malformed matrix"
  | otherwise =
      let SNF d u v = smithInteger (Matrix r c (map (map toInteger) rows))
      in SNF (checked d) (checked u) (checked v)
  where
    checked :: Matrix Integer -> Matrix a
    checked (Matrix h w xs) =
      let ys = map (map fromInteger) xs
      in if and (zipWith (\row exact -> and (zipWith (\value want -> toInteger value == want) row exact)) ys xs)
         then Matrix h w ys
         else error "smithNormalForm: result does not fit the requested integral type"

-- Work over unbounded integers before checking each returned matrix entry.
smithInteger :: Matrix Integer -> SNF Integer
smithInteger initialA =
  let uInit = matIdentity m
      vInit = matIdentity n
  in go 0 initialA uInit vInit
  where
    m = matRows initialA
    n = matCols initialA

    go !step mat u v
      | step >= min m n =
          let (dFinal, uFinal) = makeDiagonalPositive mat u
          in SNF dFinal uFinal v
      | otherwise =
          -- Find non-zero pivot entry in submatrix [step .. m-1] x [step .. n-1]
          case findPivot step mat of
            Nothing ->
              let (dFinal, uFinal) = makeDiagonalPositive mat u
              in SNF dFinal uFinal v
            Just (pRow, pCol) ->
              let -- Move pivot to position (step, step)
                  mat1 = if pRow /= step then swapRows step pRow mat else mat
                  u1   = if pRow /= step then swapRows step pRow u else u
                  mat2 = if pCol /= step then swapCols step pCol mat1 else mat1
                  v2   = if pCol /= step then swapCols step pCol v else v
                  -- Clear column and row at step
                  (mat3, u3, v3) = clearStep step mat2 u1 v2
              in go (step + 1) mat3 u3 v3

    findPivot step mat =
      let nonZeros = [ (i, j, abs (matGet mat i j))
                     | i <- [step .. m - 1]
                     , j <- [step .. n - 1]
                     , matGet mat i j /= 0
                     ]
      in case nonZeros of
           [] -> Nothing
           _  ->
             -- Choose pivot with minimal absolute value to accelerate Euclidean steps
             let (minI, minJ, _) = foldl1' (\acc@(_, _, v1) cand@(_, _, v2) ->
                                              if v2 < v1 then cand else acc
                                           ) nonZeros
             in Just (minI, minJ)

    foldl1' _ [] = error "foldl1': empty list"
    foldl1' f (x:xs) = foldl f x xs

    -- Every nonzero remainder becomes the new pivot with strictly smaller
    -- absolute value. Once its row and column are clear, the pivot must
    -- divide the trailing block; otherwise expose a remainder by adding a
    -- row. All operations are unimodular and mirrored in U/V.
    clearStep step mat u v =
      let pivot = matGet mat step step
          below = [i | i <- [step+1..m-1], matGet mat i step /= 0]
          right = [j | j <- [step+1..n-1], matGet mat step j /= 0]
          interior = [(i,j) | i <- [step+1..m-1], j <- [step+1..n-1],
                              matGet mat i j `rem` pivot /= 0]
      in case below of
           i:_ ->
             let q = matGet mat i step `quot` pivot
                 nextM = addRowMultiple i step (-q) mat
                 nextU = addRowMultiple i step (-q) u
             in if matGet nextM i step == 0
                then clearStep step nextM nextU v
                else clearStep step (swapRows i step nextM) (swapRows i step nextU) v
           [] -> case right of
             j:_ ->
               let q = matGet mat step j `quot` pivot
                   nextM = addColMultiple j step (-q) mat
                   nextV = addColMultiple j step (-q) v
               in if matGet nextM step j == 0
                  then clearStep step nextM u nextV
                  else clearStep step (swapCols j step nextM) u (swapCols j step nextV)
             [] -> case interior of
               (i,_):_ -> clearStep step (addRowMultiple step i 1 mat)
                                        (addRowMultiple step i 1 u) v
               [] -> (mat,u,v)

    makeDiagonalPositive mat u =
      let r = min m n
      in foldl (\(curM, curU) i ->
                  let diagVal = matGet curM i i
                  in if diagVal < 0
                     then (scaleRow i (-1) curM, scaleRow i (-1) curU)
                     else (curM, curU)
               ) (mat, u) [0 .. r - 1]

-- | A deterministic first failure of a Smith normal-form certificate.
-- Matrix and diagonal indices are zero-based. Shape checks precede indexing.
data SNFVerificationError
  = MalformedInput
  | MalformedDiagonal
  | MalformedRowWitness
  | MalformedColumnWitness
  | DiagonalDimensions
  | RowWitnessDimensions
  | ColumnWitnessDimensions
  | NonDiagonalEntry Int Int
  | NegativeInvariantFactor Int
  | NonZeroAfterZero Int
  | DivisibilityViolation Int
  | RowWitnessDeterminant Integer
  | ColumnWitnessDeterminant Integer
  | WitnessProductMismatch
  deriving (Eq, Show, Generic)

-- | Verify canonical Smith form and exact unimodular transformation witnesses.
-- A successful product equality alone is not a certificate. Convert integral
-- entries to Integer before arithmetic so bounded Integral instances cannot
-- accidentally certify a wrapped product or determinant.
verifySNF :: forall a. (Eq a, Integral a) => Matrix a -> SNF a -> Bool
verifySNF a certificate = case verifySNFDetailed a certificate of
  Right () -> True
  Left _ -> False

-- | Diagnose the first failed certificate obligation, without rerunning the
-- decomposition. The Boolean verifier and this API share the same checks.
verifySNFDetailed :: forall a. (Eq a, Integral a) => Matrix a -> SNF a -> Either SNFVerificationError ()
verifySNFDetailed origA (SNF d u v)
  | not (validShape origA) = Left MalformedInput
  | not (validShape d) = Left MalformedDiagonal
  | not (validShape u) = Left MalformedRowWitness
  | not (validShape v) = Left MalformedColumnWitness
  | matRows d /= m || matCols d /= n = Left DiagonalDimensions
  | matRows u /= m || matCols u /= m = Left RowWitnessDimensions
  | matRows v /= n || matCols v /= n = Left ColumnWitnessDimensions
  | (i,j):_ <- offDiagonal = Left (NonDiagonalEntry i j)
  | i:_ <- negative = Left (NegativeInvariantFactor i)
  | i:_ <- afterZero = Left (NonZeroAfterZero i)
  | i:_ <- nondividing = Left (DivisibilityViolation i)
  | abs uDet /= 1 = Left (RowWitnessDeterminant uDet)
  | abs vDet /= 1 = Left (ColumnWitnessDeterminant vDet)
  | matMul (matMul uInt (asInteger origA)) vInt /= asInteger d = Left WitnessProductMismatch
  | otherwise = Right ()
  where
    m = matRows origA
    n = matCols origA
    offDiagonal = [(i,j) | i <- [0..m-1], j <- [0..n-1], i /= j, matGet d i j /= 0]
    diags = [toInteger (matGet d i i) | i <- [0..min m n-1]]
    positive = takeWhile (> 0) diags
    negative = [i | (i,x) <- zip [0..] diags, x < 0]
    afterZero = [i | (i,x) <- zip [length positive..] (drop (length positive) diags), x /= 0]
    nondividing = [i | (i,(x,y)) <- zip [1..] (zip positive (drop 1 positive)), y `rem` x /= 0]
    validShape (Matrix r c rows) =
      r >= 0 && c >= 0 && length rows == r && all ((== c) . length) rows
    asInteger (Matrix r c rows) = Matrix r c (map (map toInteger) rows)
    uInt = asInteger u
    vInt = asInteger v
    uDet = bareissDeterminant uInt
    vDet = bareissDeterminant vInt
