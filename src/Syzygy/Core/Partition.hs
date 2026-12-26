-- | Exact bounded mathematical partitions via the odd/distinct binary bijection.
module Syzygy.Core.Partition (oddToDistinct, distinctToOdd) where

import Data.List (sort, group)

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
