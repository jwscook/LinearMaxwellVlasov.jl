"""
The function gives the same answers for a given set of inputs.
Calculate the key given the inputs and the (identity) operator for storing
and retrieving values. The species is not part of the key because the
outer dictionary of caches is already keyed on the species (see `typehash`).
"""
function (::Type{CacheKeyAndOp{GeneralCache}})(species::AbstractKineticSpecies,
    config::Configuration)
  ω = config.frequency
  kz = parallel(config.wavenumber)
  k⊥ = perpendicular(config.wavenumber)
  hashsig = (kz, k⊥, ω, uniqueid(config.options))
  key = foldr(hash, hashsig; init=UInt64(2^31 + Int32(typeof(hashsig).hash)))
  return key, CacheOp{GeneralCacheOp}(false)
end

struct GeneralCacheOp <: AbstractCacheOpType end

# Identity operator for storing and retreiving values from CacheDict
(cp::CacheOp{GeneralCacheOp})(x) = x
