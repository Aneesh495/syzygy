{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE DeriveGeneric #-}

module Syzygy.Monomial.Packed
  ( PackedMonomial(..)
  , packMonomial
  , unpackMonomial
  , packedDegree
  , packedMul
  , packedDivides
  , packedDiv
  , packedLCM
  , packedGCD
  , packedCoprime
  , packedZero
  ) where

import Data.Bits (shiftL, shiftR, (.&.), (.|.))
import Data.Word (Word64)
import GHC.Generics (Generic)

-- | Bit-packed 64-bit exponent vector supporting up to 7 variables with degrees up to 255.
-- Layout:
-- Bits [63:56]: Total degree (8 bits)
-- Bits [55:48]: Exponent x_0 (8 bits)
-- Bits [47:40]: Exponent x_1 (8 bits)
-- Bits [39:32]: Exponent x_2 (8 bits)
-- Bits [31:24]: Exponent x_3 (8 bits)
-- Bits [23:16]: Exponent x_4 (8 bits)
-- Bits [15:8]:  Exponent x_5 (8 bits)
-- Bits [7:0]:   Exponent x_6 (8 bits)
newtype PackedMonomial = PackedMonomial { unPackedMonomial :: Word64 }
  deriving (Eq, Ord, Generic)

-- | Zero monomial 1 = x_0^0 ... x_6^0.
packedZero :: PackedMonomial
packedZero = PackedMonomial 0

-- | Packs an exponent list of length <= 7 into a 64-bit word.
packMonomial :: [Int] -> PackedMonomial
packMonomial exps
  | length exps > 7 || any (< 0) exps || any (> 255) exps || sum (map toInteger exps) > 255 =
      error "packMonomial: exponents or total degree exceed packed representation"
  | otherwise =
      let padded = take 7 (exps ++ repeat 0)
          degWord = fromIntegral (sum padded) :: Word64
          packVar (idx, val) = (fromIntegral val :: Word64) `shiftL` ((6 - idx) * 8)
          varWords = foldl (.|.) 0 (map packVar (zip [0 :: Int .. 6] padded))
      in PackedMonomial ((degWord `shiftL` 56) .|. varWords)

-- | Unpacks a PackedMonomial back to an exponent list of length n (n <= 7).
unpackMonomial :: Int -> PackedMonomial -> [Int]
unpackMonomial n (PackedMonomial w) =
  let numVars = min 7 (max 0 n)
      extractVar idx =
        let shiftBits = (6 - idx) * 8
            val = (w `shiftR` shiftBits) .&. 0xFF
        in fromIntegral val
  in [ extractVar i | i <- [0 .. numVars - 1] ]

-- | Extracts the total degree directly from the top byte in O(1).
packedDegree :: PackedMonomial -> Int
packedDegree (PackedMonomial w) =
  fromIntegral ((w `shiftR` 56) .&. 0xFF)

-- | Multiplies two packed monomials: adds total degree and component exponents.
packedMul :: PackedMonomial -> PackedMonomial -> PackedMonomial
packedMul u v = packMonomial (zipWith (+) (checkedExponents u) (checkedExponents v))

-- | Validate the cached degree before algebraic operations on the public constructor.
checkedExponents :: PackedMonomial -> [Int]
checkedExponents value =
  let exps = unpackMonomial 7 value
  in if sum exps == packedDegree value
     then exps
     else error "PackedMonomial: inconsistent cached total degree"

-- | Tests if monomial u divides monomial v.
-- u divides v iff for all variables x_i, exp(u, x_i) <= exp(v, x_i).
packedDivides :: PackedMonomial -> PackedMonomial -> Bool
packedDivides u v = and (zipWith (<=) (checkedExponents u) (checkedExponents v))

-- | Exact quotient of v / u when u divides v.
packedDiv :: PackedMonomial -> PackedMonomial -> PackedMonomial
packedDiv u v
  | packedDivides u v = packMonomial (zipWith (-) (checkedExponents v) (checkedExponents u))
  | otherwise = error "packedDiv: divisor does not divide dividend"

-- | Computes the least common multiple (LCM) of two packed monomials:
-- component-wise maximum of exponents.
packedLCM :: PackedMonomial -> PackedMonomial -> PackedMonomial
packedLCM u v = packMonomial (zipWith max (checkedExponents u) (checkedExponents v))

-- | Computes the greatest common divisor (GCD) of two packed monomials:
-- component-wise minimum of exponents.
packedGCD :: PackedMonomial -> PackedMonomial -> PackedMonomial
packedGCD u v = packMonomial (zipWith min (checkedExponents u) (checkedExponents v))

-- | Tests if two monomials are coprime: gcd(u, v) == 1.
-- Gebauer-Moller Criterion 1 states that S(f, g) reduces to 0 without division if LM(f) and LM(g) are coprime!
packedCoprime :: PackedMonomial -> PackedMonomial -> Bool
packedCoprime u v =
  packedGCD u v == packedZero

instance Show PackedMonomial where
  show pm =
    let exps = unpackMonomial 7 pm
        deg = packedDegree pm
    in "PackedMonomial " ++ show exps ++ " (deg " ++ show deg ++ ")"
