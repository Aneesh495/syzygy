-- | Exact bounded mathematical partitions via the odd/distinct binary bijection.
module Syzygy.Core.Partition (oddToDistinct, distinctToOdd, multisetInversionPolynomial, multisetDescentPolynomial, multisetDescentInversionTable, multisetNecklaceCount, narayanaPolynomial, binaryShellCoefficient, binaryShellTransform, semistandardTableauCount, semistandardWeightMoments, durfeeAreaPolynomial, multisetEqualNeighborPolynomial) where

import Data.Ratio ((%))
import Data.List (sort, group, foldl')
import qualified Data.Map.Strict as M
import Data.Array (Array, array, (!))

-- A finite list is bounded by total weight, not by machine arithmetic.
valid :: [Integer] -> Bool
valid xs = all (>0) xs && sum xs <= 4096

oddToDistinct :: [Integer] -> Maybe [Integer]
oddToDistinct xs
  | not (valid xs && all odd xs) = Nothing
  | otherwise = Just (sort (concatMap pack (group (sort xs))))
  where
    pack g = bits (head g) (length g)
    bits _ 0 = []
    bits k c = [k | odd c] ++ bits (2*k) (c `div` 2)

distinctToOdd :: [Integer] -> Maybe [Integer]
distinctToOdd xs
  | not (valid xs && all ((==1) . length) (group (sort xs))) = Nothing
  | otherwise = Just (sort (concatMap (expand 1) xs))
  where
    expand :: Int -> Integer -> [Integer]
    expand c k
      | odd k = replicate c k
      | otherwise = expand (2*c) (k `div` 2)


-- | Coefficient k counts distinct words of the prescribed multiplicities
-- with exactly k strict inversions. Equal symbols never form inversions.
-- Inserting each new largest symbol class gives a Gaussian binomial factor.
multisetInversionPolynomial :: [Int] -> Maybe [Integer]
multisetInversionPolynomial cs
  | length cs > 8 || any (\x -> x < 0 || x > 24) cs || sum cs > 24 = Nothing
  | otherwise = Just (snd (foldl' step (0, [1]) cs))
  where
    step (n, p) m = (n+m, convolution p (binary n m))
    add xs ys = zipWith (+) (take size (xs ++ repeat 0)) (take size (ys ++ repeat 0))
      where size = max (length xs) (length ys)
    convolution xs ys = foldl' add []
      [replicate k 0 ++ map (*x) ys | (k,x) <- zip [0..] xs]
    binary a b = table ! (a,b)
      where
        table :: Array (Int, Int) [Integer]
        table = array ((0,0),(a,b))
          [((i,j), if i == 0 || j == 0 then [1]
                   else add (replicate j 0 ++ table ! (i-1,j)) (table ! (i,j-1)))
          | i <- [0..a], j <- [0..b]]


-- | Exact number of cyclic rotation orbits of words with prescribed
-- multiplicities. A rotation by i partitions n positions into gcd(n,i)
-- cycles of equal length. The fixed words assign whole cycles to symbols.
multisetNecklaceCount :: [Int] -> Maybe Integer
multisetNecklaceCount cs
  | length cs > 8 || any (\x -> x < 0 || x > 60) cs || sum cs > 60 = Nothing
  | n == 0 = Just 1
  | otherwise = Just (sum [fixed i | i <- [0..n-1]] `div` toInteger n)
  where
    n = sum cs
    fact k = product [1..toInteger k]
    fixed i =
      let cycleLength = n `div` gcd n i
          sizes = map (`div` cycleLength) cs
      in if all (\x -> x `mod` cycleLength == 0) cs
         then fact (sum sizes) `div` product (map fact sizes)
         else 0

-- | The coefficient of z^k counts noncrossing set partitions of n labels
-- with k blocks, or Dyck words of semilength n with k peaks. Empty size has
-- the constant polynomial 1. Exact integer arithmetic, bounded dimensions.
narayanaPolynomial :: Int -> Maybe [Integer]
narayanaPolynomial n
  | n < 0 || n > 64 = Nothing
  | n == 0 = Just [1]
  | otherwise = Just (0 : [choose n k * choose n (k-1) `div` toInteger n | k <- [1..n]])
  where
    fact x = product [1..toInteger x]
    choose x y = fact x `div` (fact y * fact (x-y))


-- | Signed number of k-subsets by their overlap parity with an x-subset
-- of n abstract labels. These are exact Krawtchouk shell coefficients.
binaryShellCoefficient :: Int -> Int -> Int -> Maybe Integer
binaryShellCoefficient n x k
  | n < 0 || n > 64 || x < 0 || x > n || k < 0 || k > n = Nothing
  | otherwise = Just (shellCoefficient n x k)

shellCoefficient :: Int -> Int -> Int -> Integer
shellCoefficient n x k = sum
  [ (if even j then 1 else -1) * choose x j * choose (n-x) (k-j)
  | j <- [0..k] ]
  where
    choose a b
      | b < 0 || b > a = 0
      | otherwise = product [toInteger (a-b+1)..toInteger a] `div` product [1..toInteger b]

-- | Radial shell transform on integer weights of a finite abstract set.
-- Applying the transform twice multiplies all inputs by 2^n, with
-- n = length(weights)-1. No individual subset population is materialized.
binaryShellTransform :: [Integer] -> Maybe [Integer]
binaryShellTransform weights
  | null weights || length weights > 65 = Nothing
  | otherwise = Just
      [sum [w * shellCoefficient n x k | (k,w) <- zip [0..] weights] | x <- [0..n]]
  where n = length weights - 1


-- | Number of semistandard tableaux of a finite partition shape over
-- alphabet 1..alphabetSize. Rows weakly increase and columns strictly
-- increase. The hook-content specialization computes the exact count
-- without materializing tableaux. The empty shape has count one.
semistandardTableauCount :: [Int] -> Int -> Maybe Integer
semistandardTableauCount shape alphabetSize
  | alphabetSize < 0 || alphabetSize > 65 = Nothing
  | length shape > 64 || any (\x -> x <= 0 || x > 64) shape = Nothing
  | or (zipWith (<) shape (drop 1 shape)) = Nothing
  | length shape > alphabetSize = Just 0
  | otherwise =
      let factors = [(toInteger (alphabetSize+j-i),
                      toInteger (width-j+length (filter (>j) (drop (i+1) shape))))
                    | (i,width) <- zip [0..] shape, j <- [0..width-1]]
          (q,r) = product (map fst factors) `quotRem` product (map snd factors)
      in if r == 0 then Just q else Nothing


-- | Population, mean, variance and fourth central moment of the sum of
-- labels 0..alphabetSize-1 in a uniformly selected tableau. The outer
-- Nothing denotes invalid input; a zero population has no moments.
-- Hook-content factors give centered cumulants without enumerating a
-- tableau or constructing the potentially enormous weight polynomial.
semistandardWeightMoments :: [Int] -> Int -> Maybe (Integer, Maybe (Rational,Rational,Rational))
semistandardWeightMoments shape alphabetSize = do
  mass <- semistandardTableauCount shape alphabetSize
  if mass == 0 then Just (0, Nothing) else
    let factors = [(toInteger (alphabetSize+j-i),
                    toInteger (width-j+length (filter (>j) (drop (i+1) shape))))
                  | (i,width) <- zip [0..] shape, j <- [0..width-1]]
        mean = toInteger (sum shape * (alphabetSize-1)) % 2
        variance = sum [a*a-b*b | (a,b) <- factors] % 12
        fourthCumulant = negate (sum [a^4-b^4 | (a,b) <- factors]) % 120
    in Just (mass, Just (mean, variance, 3*variance*variance+fourthCumulant))


-- | Strict adjacent descent distribution for distinct words of prescribed
-- multiplicities. Via generalized Worpitzky, its generating polynomial is
-- (1-z)^(n+1) times the series with coefficient product_i choose(k+c_i,c_i).
-- Its degree is n-max(c_i): a decreasing run uses each symbol at most once.
-- This is not the inversion distribution (all ordered pairs).
multisetDescentPolynomial :: [Int] -> Maybe [Integer]
multisetDescentPolynomial cs
  | length cs > 16 || any (\x -> x < 0 || x > 128) cs || sum cs > 128 = Nothing
  | otherwise = Just [coefficient k | k <- [0..degree]]
  where
    n = sum cs
    degree = n - maximum (0:cs)
    choose :: Int -> Int -> Integer
    choose a b
      | b < 0 || b > a = 0
      | otherwise = product [toInteger (a-b+1)..toInteger a] `div` product [1..toInteger b]
    values = [product [choose (k+c) c | c <- cs] | k <- [0..degree]]
    signs = [(if even j then 1 else -1) * choose (n+1) j | j <- [0..degree]]
    coefficient k = sum (zipWith (*) (take (k+1) signs) (reverse (take (k+1) values)))


-- | Rows are strict adjacent descents, columns are all strict inversions.
-- The finite dynamic program groups prefixes with the same used
-- multiplicities, final symbol and two statistics. Appending symbol j
-- contributes one descent iff the previous symbol exceeds j, and
-- sum of used multiplicities above j inversions. Zero rows are retained.
multisetDescentInversionTable :: [Int] -> Maybe [[Integer]]
multisetDescentInversionTable cs
  | length cs > 6 || any (\x -> x < 0 || x > 12) cs || sum cs > 12 = Nothing
  | otherwise = Just [[M.findWithDefault 0 (d,i) totals | i <- [0..pairs]]
                      | d <- [0..n-maximum (0:cs)]]
  where
    n = sum cs
    pairs = sum [a*b | (k,a) <- zip [0..] cs, b <- drop (k+1) cs]
    initial = M.singleton (replicate (length cs) 0, -1, 0, 0) 1
    advance states = M.fromListWith (+)
      [ (([if k == j then u+1 else u | (k,u) <- zip [0..] used],
          j, d + fromEnum (lastLabel > j), i + sum (drop (j+1) used)), w)
      | ((used,lastLabel,d,i),w) <- M.toList states
      , (j,(u,c)) <- zip [0..] (zip used cs), u < c ]
    totals = M.fromListWith (+)
      [((d,i),w) | ((_,_,d,i),w) <- M.toList (iterate advance initial !! n)]


-- | Area coefficients of artificial integer partitions inside a rows by
-- columns rectangle, conditional on the largest square of side d.
-- Removing that square leaves independent d by (columns-d) and
-- (rows-d) by d partitions. Gaussian rectangle polynomials count these
-- via the largest-part recurrence; no floating-point approximation.
durfeeAreaPolynomial :: Int -> Int -> Int -> Maybe [Integer]
durfeeAreaPolynomial rows columns d
  | rows < 0 || rows > 20 || columns < 0 || columns > 20
      || d < 0 || d > min rows columns = Nothing
  | otherwise = Just [ M.findWithDefault 0 area terms | area <- [0..rows*columns] ]
  where
    left = rectangle d (columns-d)
    right = rectangle (rows-d) d
    terms = M.fromListWith (+)
      [(d*d+i+j, x*y) | (i,x) <- zip [0..] left, (j,y) <- zip [0..] right]
    rectangle r c = table ! (r,c)
      where
        table :: Array (Int,Int) [Integer]
        table = array ((0,0),(r,c)) [((a,b),value a b) | a <- [0..r], b <- [0..c]]
        value 0 _ = [1]
        value _ 0 = [1]
        value a b = take (a*b+1) $
          zipWith (+) (table ! (a,b-1) ++ repeat 0)
                      (replicate b 0 ++ table ! (a-1,b) ++ repeat 0)

-- | Equal-neighbor histogram over distinct abstract multiset words.
-- Contract chosen consecutive occurrence bonds within each symbol class.
-- A word with B actual equal neighbors contributes C(B,j) to moment j;
-- binomial inversion then recovers the exact coefficient at B = k.
multisetEqualNeighborPolynomial :: [Int] -> Maybe [Integer]
multisetEqualNeighborPolynomial cs
  | length cs > 8 || any (\x -> x < 0 || x > 24) cs || sum cs > 24 = Nothing
  | otherwise = Just [sum [(-1)^(j-k) * choose j k * moment j | j <- [k..cap]] | k <- [0..cap]]
  where
    cap = sum (map (max 0 . subtract 1) cs)
    factorial :: Int -> Integer
    factorial n = product [1..toInteger n]
    choose :: Int -> Int -> Integer
    choose n k
      | k < 0 || k > n = 0
      | otherwise = factorial n `div` (factorial k * factorial (n-k))
    multinomial xs = factorial (sum xs) `div` product (map factorial xs)
    choices = sequence [[(c-r,r,choose (max 0 (c-1)) r) | r <- [0..max 0 (c-1)]] | c <- cs]
    moments = M.fromListWith (+)
      [(sum [r | (_,r,_) <- picked], product [w | (_,_,w) <- picked] *
        multinomial [c | (c,_,_) <- picked]) | picked <- choices]
    moment j = M.findWithDefault 0 j moments
