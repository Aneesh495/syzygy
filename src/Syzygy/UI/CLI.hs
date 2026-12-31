{-# LANGUAGE BangPatterns #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# OPTIONS_GHC -Wno-type-defaults #-}

{- |
Module      : Syzygy.UI.CLI
Description : Command line interface, argument parser, and subcommand dispatcher
Copyright   : (c) 2026 Aneesh Krishna
License     : MIT

Command line interface for Syzygy.
Supports non-interactive batch commands for automated pipelines and an
interactive REPL:
  syzygy repl                          Launch interactive session
  syzygy grobner [OPTIONS] <POLYS...>  Compute Groebner basis
  syzygy betti [OPTIONS] <POLYS...>    Compute minimal resolution and Betti table
  syzygy raymarch <SURFACE>            Render 3D algebraic variety in terminal
  syzygy sheaf <SPACE>                 Compute cellular sheaf cohomology
  syzygy smith <ROWS> <COLS> <ENTRIES>  Exact integer Smith normal form and witnesses
-}
module Syzygy.UI.CLI
  ( mainCLI
  ) where

import System.Environment (getArgs)
import System.Exit (exitFailure, exitSuccess)
import System.IO (hPutStrLn, stderr)
import Text.Read (readMaybe)
import Syzygy.Linear.Matrix (Matrix(..))
import Syzygy.Linear.SmithNormalForm (SNF(..), smithNormalForm, invariantFactors, abelianGroupStructure, verifySNFDetailed)
import Data.Char (toLower)
import Data.List (isPrefixOf)
import Syzygy.Core.Rational (Rat)
import Syzygy.Monomial.Order (MonomialOrder(..))
import Syzygy.Polynomial.Base (Poly(..))
import Syzygy.Polynomial.Parser (parsePoly, defaultVarNames)
import Syzygy.Polynomial.Pretty (prettyUnicode)
import Syzygy.Grobner.Buchberger (buchberger)
import Syzygy.Grobner.F4 (f4)
import Syzygy.Grobner.Reduce (reducedGrobnerBasis)
import Syzygy.Resolution.FreeResolution (freeResolution)
import Syzygy.Resolution.Minimization (minimizeComplex)
import Syzygy.Resolution.Betti (computeBettiTable)
import Syzygy.UI.BettiTable (renderBettiTableAnsi, renderBettiDiagnostics)
import Syzygy.UI.VarietyVisualizer
  ( raymarchVariety3D
  , whitneyUmbrella
  , clebschCubic
  , cayleyCubic
  , kummerSurface
  , torusVariety
  , sphereVariety
  )
import Syzygy.Sheaf.Complex
  ( circleComplex
  , sphere2Complex
  , torusComplex
  )
import Syzygy.Sheaf.CellularSheaf (constantSheaf1D)
import Syzygy.Sheaf.Cohomology (allSheafBettiNumbers, sheafEulerCharacteristic)
import Syzygy.UI.REPL (runREPL)

-- | Main entry point for command-line execution.
mainCLI :: IO ()
mainCLI = do
  args <- getArgs
  case args of
    [] -> runREPL
    ("repl" : _) -> runREPL
    ("help" : _) -> printUsage >> exitSuccess
    ("--help" : _) -> printUsage >> exitSuccess
    ("-h" : _) -> printUsage >> exitSuccess
    ("grobner" : rest) -> runGrobner rest
    ("gb" : rest) -> runGrobner rest
    ("betti" : rest) -> runBetti rest
    ("res" : rest) -> runBetti rest
    ("raymarch" : rest) -> runRaymarch rest
    ("sheaf" : rest) -> runSheaf rest
    ("smith" : rest) -> runSmith rest
    unknown -> do
      putStrLn $ "Error: Unknown subcommand '" ++ unwords unknown ++ "'"
      printUsage
      exitFailure

-- | Prints CLI usage documentation.
printUsage :: IO ()
printUsage = putStrLn $ unlines
  [ "Syzygy - Computational Algebraic Geometry Engine"
  , "Usage: syzygy <command> [options] [arguments]"
  , ""
  , "Commands:"
  , "  repl                     Start interactive algebraic geometry session (default)"
  , "  grobner [polys...]       Compute reduced Groebner basis"
  , "  betti [polys...]         Compute minimal graded free resolution & Betti table"
  , "  raymarch <surface>       Raymarch 3D variety (whitney|clebsch|cayley|kummer|torus|sphere)"
  , "  sheaf <space>            Compute sheaf cohomology & Betti numbers (circle|sphere|torus)"
  , "  smith ROWS COLS ENTRIES  Exact Smith decomposition (row-major integers)"
  , ""
  , "Options:"
  , "  --order <lex|deglex|grevlex>  Set monomial ordering (default: grevlex)"
  , "  --vars x,y,z                  Set variable names (default: x,y,z,w)"
  , "  --algorithm <buchberger|f4>   Groebner solver (default: buchberger)"
  ]

-- | Bounded exact integer Smith decomposition for reproducible CLI use.
-- Each argument is a single decimal integer; dimensions 0..8 are accepted.
runSmith :: [String] -> IO ()
runSmith args = case args of
  rowText : colText : values
    | Just rows <- dimension rowText
    , Just cols <- dimension colText
    , length values == rows * cols
    , Just entries <- mapM decimalInteger values -> do
        let a = Matrix rows cols
                  [take cols (drop (index * cols) entries) | index <- [0..rows-1]]
            certificate = smithNormalForm a
        case verifySNFDetailed a certificate of
          Left failure -> hPutStrLn stderr ("Smith certificate rejected: " ++ show failure) >> exitFailure
          Right () -> do
            let (freeRank, torsion) = abelianGroupStructure certificate
                matrixRows (Matrix _ _ xs) = xs
            putStrLn "verified=true"
            putStrLn ("factors=" ++ show (invariantFactors certificate))
            putStrLn ("free-rank=" ++ show freeRank)
            putStrLn ("torsion=" ++ show torsion)
            putStrLn ("D=" ++ show (matrixRows (snfD certificate)))
            putStrLn ("U=" ++ show (matrixRows (snfU certificate)))
            putStrLn ("V=" ++ show (matrixRows (snfV certificate)))
  _ -> hPutStrLn stderr "Usage: syzygy smith ROWS COLS ROW_MAJOR_ENTRIES (dimensions 0..8, at most 12 decimal digits per integer)" >> exitFailure
  where
    digits s = not (null s) && all (\ch -> ch >= '0' && ch <= '9') s
    dimension s
      | length s <= 2 && digits s =
          case readMaybe s of
            Just n | n >= 0 && n <= 8 -> Just (n :: Int)
            _ -> Nothing
      | otherwise = Nothing
    decimalInteger s =
      let (negative, body) = case s of
            '-':rest -> (True, rest)
            '+':rest -> (False, rest)
            _ -> (False, s)
      in if length body <= 12 && digits body
         then fmap (\value -> if negative then negate value else value) (readMaybe body :: Maybe Integer)
         else Nothing

-- | Parses command line options and separates polynomial strings.
parseOptions :: [String] -> (MonomialOrder, [String], [String])
parseOptions args = go DegRevLex (take 4 defaultVarNames) [] args
  where
    go ord vars polys [] = (ord, vars, reverse polys)
    go _ vars polys ("--order" : o : rest) =
      let newOrd = case map toLower o of
                     "lex"     -> Lex
                     "deglex"  -> DegLex
                     _         -> DegRevLex
      in go newOrd vars polys rest
    go ord _ polys ("--vars" : v : rest) =
      let newVars = splitCommas v
      in go ord newVars polys rest
    go ord vars polys (p : rest)
      | "--" `isPrefixOf` p = go ord vars polys rest
      | otherwise = go ord vars (p : polys) rest

    splitCommas [] = []
    splitCommas s =
      let (item, rest) = break (== ',') s
      in item : case rest of
                  [] -> []
                  (_:xs) -> splitCommas xs

-- | Select an explicit solver without allowing silent algorithm fallback.
data GroebnerAlgorithm = BuchbergerAlgorithm | F4Algorithm

algorithmName :: GroebnerAlgorithm -> String
algorithmName BuchbergerAlgorithm = "buchberger"
algorithmName F4Algorithm = "f4"

selectGrobnerAlgorithm :: [String] -> Either String (GroebnerAlgorithm, [String])
selectGrobnerAlgorithm = go Nothing []
  where
    go selected acc [] =
      Right (maybe BuchbergerAlgorithm id selected, reverse acc)
    go _ _ ["--algorithm"] = Left "--algorithm requires buchberger or f4"
    go (Just _) _ ("--algorithm" : _ : _) = Left "--algorithm may be specified only once"
    go Nothing acc ("--algorithm" : value : rest) =
      case map toLower value of
        "buchberger" -> go (Just BuchbergerAlgorithm) acc rest
        "f4" -> go (Just F4Algorithm) acc rest
        _ -> Left ("unknown --algorithm '" ++ value ++ "'; expected buchberger or f4")
    go selected acc (arg : rest)
      | "--algorithm=" `isPrefixOf` arg =
          Left "use --algorithm followed by buchberger or f4"
      | otherwise = go selected (arg : acc) rest

-- | Batch execution: computes and prints reduced Groebner basis.
runGrobner :: [String] -> IO ()
runGrobner args =
  case selectGrobnerAlgorithm args of
    Left err -> hPutStrLn stderr ("Error: " ++ err) >> exitFailure
    Right (algorithm, remaining) -> do
      let (ord, vars, polyStrs) = parseOptions remaining
      if null polyStrs
        then putStrLn "Error: No polynomials provided for Groebner basis computation." >> exitFailure
        else case mapM (parsePoly ord vars) polyStrs of
               Left err -> putStrLn ("Parse error: " ++ err) >> exitFailure
               Right (polys :: [Poly Rat]) -> do
                 let raw = case algorithm of
                             BuchbergerAlgorithm -> buchberger polys
                             F4Algorithm -> f4 polys
                     gb = reducedGrobnerBasis raw
                 putStrLn ("Algorithm: " ++ algorithmName algorithm)
                 putStrLn "\ESC[1mReduced Groebner Basis:\ESC[0m"
                 mapM_ (\(i, g) -> putStrLn $ "  g_" ++ show (i :: Int) ++ " = " ++ prettyUnicode vars g) (zip [1..] gb)

-- | Batch execution: computes minimal resolution, Betti table, and homological invariants.
runBetti :: [String] -> IO ()
runBetti args = do
  let (ord, vars, polyStrs) = parseOptions args
      n = length vars
  if null polyStrs
    then putStrLn "Error: No polynomials provided for Betti table computation." >> exitFailure
    else case mapM (parsePoly ord vars) polyStrs of
           Left err -> putStrLn ("Parse error: " ++ err) >> exitFailure
           Right (polys :: [Poly Rat]) -> do
             let fullRes = freeResolution ord n polys
                 minRes = minimizeComplex ord fullRes
                 bt = computeBettiTable minRes
             putStrLn "\ESC[1mMinimal Graded Free Resolution Betti Table:\ESC[0m"
             putStr (renderBettiTableAnsi bt)
             putStr (renderBettiDiagnostics bt)

-- | Batch execution: raymarches a 3D algebraic variety.
runRaymarch :: [String] -> IO ()
runRaymarch args = do
  let name = case args of (x:_) -> map toLower x; [] -> "whitney"
      surface = case name of
        "clebsch" -> clebschCubic
        "cayley"  -> cayleyCubic
        "kummer"  -> kummerSurface
        "torus"   -> torusVariety 1.2 0.5
        "sphere"  -> sphereVariety 1.2
        _         -> whitneyUmbrella
  putStrLn $ "\ESC[1mRaymarching Algebraic Variety: " ++ name ++ "\ESC[0m"
  putStr (raymarchVariety3D surface 70 30)

-- | Batch execution: computes sheaf cohomology.
runSheaf :: [String] -> IO ()
runSheaf args = do
  let name = case args of (x:_) -> map toLower x; [] -> "torus"
      (label, complex) = case name of
        "sphere" -> ("2-Sphere S^2", sphere2Complex)
        "circle" -> ("Circle S^1", circleComplex 4)
        _        -> ("2-Torus T^2", torusComplex)
      sheaf = constantSheaf1D complex
      bettis = allSheafBettiNumbers sheaf
      chi = sheafEulerCharacteristic sheaf
  putStrLn $ "\ESC[1mCellular Sheaf Cohomology on " ++ label ++ ":\ESC[0m"
  putStrLn $ "  Betti numbers [b_0, b_1, ...]: " ++ show bettis
  putStrLn $ "  Euler characteristic chi      : " ++ show chi
