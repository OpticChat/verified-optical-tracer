import Lake
open Lake DSL

package «VerifiedOptics» where

@[default_target]
lean_lib «VerifiedOptics» where
  roots := #[`VerifiedOptics.MediumState]
