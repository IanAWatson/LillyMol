#include "Molecule_Tools/make_these_molecules_lib.h"

#include <utility>

#include "Foundational/iwstring/iw_stl_hash_map.h"

#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/iwreaction.h"
#include "Molecule_Lib/standardise.h"

namespace make_these_molecules {
namespace {

typedef IW_STL_Hash_Map<IWString, Molecule_and_Embedding*> ID_to_Molecule;

class Set_of_Reagents : public ID_to_Molecule {
 private:
  IWString _fname;

 public:
  ~Set_of_Reagents();

  const IWString&
  fname() const {
    return _fname;
  }

  int read_reagents(const char*, FileType, int largest_fragment,
                    Chemical_Standardisation& standardisation, IWString& error);
  int read_reagents(data_source_and_type<Molecule_and_Embedding>&, int largest_fragment,
                    Chemical_Standardisation& standardisation, IWString& error);

  int
  number_reagents() const {
    return size();
  }

  Molecule_and_Embedding* operator[](const IWString&) const;

  int ensure_sidechains_match_reaction_queries(Reaction_Site& q, const IWString& rname,
                                               int take_first_of_multiple_matches,
                                               int ok_no_match, IWString& error);
};

Set_of_Reagents::~Set_of_Reagents() {
  for (auto i : *this) {
    delete i.second;
  }

  return;
}

int
Set_of_Reagents::read_reagents(const char* fname, FileType input_type,
                               int largest_fragment,
                               Chemical_Standardisation& standardisation,
                               IWString& error) {
  data_source_and_type<Molecule_and_Embedding> input(input_type, fname);

  if (!input.good()) {
    error << "Set_of_Reagents::read_reagents:cannot open '" << fname << "'";
    return 0;
  }

  _fname = fname;

  return read_reagents(input, largest_fragment, standardisation, error);
}

int
Set_of_Reagents::read_reagents(data_source_and_type<Molecule_and_Embedding>& input,
                               int largest_fragment,
                               Chemical_Standardisation& standardisation,
                               IWString& error) {
  while (std::unique_ptr<Molecule_and_Embedding> m{input.next_molecule()}) {
    if (largest_fragment) {
      m->reduce_to_largest_fragment_carefully();
    }
    if (standardisation.active()) {
      standardisation.process(*m);
    }

    const_IWSubstring token;
    int pos = 0;
    if (!m->name().nextword(token, pos)) {
      error << "Set_of_Reagents::read_reagents:missing identifier in '" << _fname << "'";
      return 0;
    }
    const IWString id(token);
    if (!emplace(id, m.get()).second) {
      error << "Set_of_Reagents::read_reagents:duplicate identifier '" << id << "' in '"
            << _fname << "'";
      return 0;
    }
    m.release();
  }

  if (input.stopped_because_of_error()) {
    error << "Set_of_Reagents::read_reagents:error reading '" << _fname << "'";
    return 0;
  }
  return size();
}

Molecule_and_Embedding*
Set_of_Reagents::operator[](const IWString& s) const {
  const auto f = ID_to_Molecule::find(s);

  if (f == ID_to_Molecule::end()) {
    return nullptr;
  }

  return (*f).second;
}

// Do substructure search `q` into each of our regents and store the embeddings.
// If ok_no_match is true, then it is OK to leave some Molecule_and_Embedding's
// that we own with no embedding. They will be ignored during subsequent processing.

int
Set_of_Reagents::ensure_sidechains_match_reaction_queries(
    Reaction_Site& q, const IWString& rname, int take_first_of_multiple_matches,
    int ok_no_match, IWString& error) {
  int number_failed = 0;
  IWString first_error;
  for (const auto& [id, m] : *this) {
    Substructure_Results sresults;
    const int nhits = q.substructure_search(m, sresults);
    if (nhits == 1 || (nhits > 1 && take_first_of_multiple_matches)) {
      m->set_embedding(*sresults.embedding(0));
      continue;
    }
    ++number_failed;
    if (first_error.empty()) {
      first_error << nhits << " hits to reaction '" << rname << "' in reagent '"
                  << m->name() << "' " << m->smiles();
    }
  }
  if (number_failed == 0 || ok_no_match) {
    return 1;
  }
  error << first_error << " in '" << _fname << "'";
  return 0;
}

}  // namespace

class Generator::Impl {
 public:
  explicit Impl(const Options& options) : _options(options) {
  }

  const Options _options;
  std::unique_ptr<Chemical_Standardisation> _standardisation =
      std::make_unique<Chemical_Standardisation>();
  Sidechain_Match_Conditions _smc;

  struct Sidechain_Source {
    int _reaction;
    int _sidechain;
    int _reagent_set;
  };

  std::vector<Sidechain_Source> _sources;
  std::unique_ptr<IWReaction[]> _reactions;
  std::unique_ptr<Set_of_Reagents[]> _reagents;
  int _number_reactions = 0;
  int _number_reagent_sets = 0;
  bool _ready = false;
  IWString _last_error;

  class Borrowed_Reagents {
   private:
    IWReaction* _reactions;
    const std::vector<Sidechain_Source>& _sources;

   public:
    Borrowed_Reagents(IWReaction* reactions, const std::vector<Sidechain_Source>& sources)
        : _reactions(reactions), _sources(sources) {
    }

    ~Borrowed_Reagents() {
      for (const Sidechain_Source& source : _sources) {
        if (source._reagent_set < 0) {
          continue;
        }
        Sidechain_Reaction_Site* site =
            _reactions[source._reaction].sidechain(source._sidechain);
        if (site->number_reagents() > 0) {
          site->remove_first_reagent_no_delete();
        }
      }
    }
  };

  GenerationResult Make(const std::vector<Molecule_and_Embedding*>& reagents,
                        const IWString& name_stem);
};

Generator::Generator(const Options& options) : _impl(std::make_unique<Impl>(options)) {
}

Generator::~Generator() = default;

bool
Generator::SetStandardisation(std::unique_ptr<Chemical_Standardisation> standardisation) {
  _impl->_last_error.resize(0);
  if (_impl->_ready || !standardisation) {
    _impl->_last_error =
        "Cannot replace standardisation after loading reagents or with nullptr";
    return false;
  }
  _impl->_standardisation = std::move(standardisation);
  return true;
}

bool
Generator::ReadReactions(const std::vector<IWString>& filenames, ReactionFormat format) {
  IWString& error = _impl->_last_error;
  error.resize(0);
  if (_impl->_reactions) {
    error = "Reactions have already been loaded";
    return false;
  }
  if (filenames.empty()) {
    error = "Must specify at least one reaction";
    return false;
  }
  auto reactions = std::make_unique<IWReaction[]>(filenames.size());
  std::vector<Impl::Sidechain_Source> sources;
  int next_reagent_set = 1;
  for (uint32_t i = 0; i < filenames.size(); ++i) {
    IWString fname(filenames[i]);
    const bool ok = format == ReactionFormat::kTextProto
                        ? reactions[i].Read(fname)
                        : reactions[i].do_read(fname, _impl->_smc);
    if (!ok) {
      error << "Cannot build reaction from '" << filenames[i] << "'";
      return false;
    }
    for (int j = 0; j < reactions[i].number_sidechains(); ++j) {
      const int n = reactions[i].sidechain(j)->number_reagents();
      if (n > 1) {
        error << "Reaction " << i << " sidechain " << j
              << " must contain at most one embedded reagent";
        return false;
      }
      sources.push_back({static_cast<int>(i), j, n == 0 ? next_reagent_set++ : -1});
    }
  }
  _impl->_reactions = std::move(reactions);
  _impl->_sources = std::move(sources);
  _impl->_number_reactions = filenames.size();
  _impl->_number_reagent_sets = next_reagent_set;
  return true;
}

bool
Generator::ReadReagents(const std::vector<IWString>& filenames, FileType input_type) {
  IWString& error = _impl->_last_error;
  error.resize(0);
  if (!_impl->_reactions || _impl->_ready) {
    error = "Load reactions first; reagent sets can only be loaded once";
    return false;
  }
  if (filenames.size() != static_cast<size_t>(_impl->_number_reagent_sets)) {
    error << "Expected " << _impl->_number_reagent_sets
          << " reagent files including the scaffold, got " << filenames.size();
    return false;
  }
  auto reagents = std::make_unique<Set_of_Reagents[]>(filenames.size());
  const Options& options = _impl->_options;
  for (uint32_t i = 0; i < filenames.size(); ++i) {
    IWString fname(filenames[i]);
    FileType type = input_type;
    if (type == FILE_TYPE_INVALID) {
      type = discern_file_type_from_name(filenames[i]);
      if (type == FILE_TYPE_INVALID) {
        error << "Cannot determine input type for '" << filenames[i] << "'";
        return false;
      }
    }
    if (!reagents[i].read_reagents(fname.null_terminated_chars(), type,
                                   options.reduce_reagents_to_largest_fragment(),
                                   *_impl->_standardisation, error)) {
      if (error.empty()) {
        error << "Cannot assemble reagents '" << filenames[i] << "' (empty file)";
      }
      return false;
    }
  }
  if (!reagents[0].ensure_sidechains_match_reaction_queries(
          _impl->_reactions[0], _impl->_reactions[0].comment(),
          options.take_first_match(), options.allow_nonmatching_reagents(), error)) {
    return false;
  }
  for (const Impl::Sidechain_Source& source : _impl->_sources) {
    if (source._reagent_set < 0) {
      continue;
    }
    auto& site = *_impl->_reactions[source._reaction].sidechain(source._sidechain);
    if (!reagents[source._reagent_set].ensure_sidechains_match_reaction_queries(
            site, _impl->_reactions[source._reaction].comment(),
            options.take_first_match(), options.allow_nonmatching_reagents(), error)) {
      return false;
    }
  }
  _impl->_reagents = std::move(reagents);
  _impl->_ready = true;
  return true;
}

GenerationResult
Generator::Make(const std::vector<IWString>& reagent_ids, const IWString& name_stem) {
  if (!_impl->_ready) {
    return {Status::kNotReady, nullptr,
            "Reactions and reagents must be loaded before generation"};
  }
  if (reagent_ids.size() != static_cast<size_t>(_impl->_number_reagent_sets)) {
    IWString error;
    error << "Incorrect number reagents specified, found " << reagent_ids.size()
          << " expected " << _impl->_number_reagent_sets;
    return {Status::kIncorrectReagentCount, nullptr, error};
  }
  std::vector<Molecule_and_Embedding*> reagents;
  reagents.reserve(reagent_ids.size());
  for (uint32_t i = 0; i < reagent_ids.size(); ++i) {
    Molecule_and_Embedding* m = _impl->_reagents[i][reagent_ids[i]];
    if (!m) {
      IWString error;
      error << "Cannot find molecule for '" << reagent_ids[i] << "' in reagent file '"
            << _impl->_reagents[i].fname() << "'";
      return {Status::kUnknownReagent, nullptr, error};
    }
    reagents.push_back(m);
  }
  return _impl->Make(reagents, name_stem);
}

GenerationResult
Generator::Impl::Make(const std::vector<Molecule_and_Embedding*>& reagents,
                      const IWString& name_stem) {
  // Validate every selected reagent before changing any reaction site.
  for (const Molecule_and_Embedding* reagent : reagents) {
    if (reagent->embedding().empty()) {
      IWString error;
      error << "No usable reaction match for reagent '" << reagent->name() << "'";
      return {Status::kReagentDoesNotMatch, nullptr, error};
    }
  }

  Borrowed_Reagents borrowed(_reactions.get(), _sources);
  for (const Sidechain_Source& source : _sources) {
    if (source._reagent_set < 0) {
      continue;
    }
    Sidechain_Reaction_Site* site =
        _reactions[source._reaction].sidechain(source._sidechain);
    if (!site->add_reagent_embedding_identified(reagents[source._reagent_set], _smc)) {
      IWString error;
      error << "Cannot install reagent for reaction " << source._reaction << " sidechain "
            << source._sidechain;
      return {Status::kReactionFailed, nullptr, error};
    }
  }

  IWString mname(name_stem);
  if (!mname.empty()) {
    mname << _options.component_separator();
  }
  mname << reagents[0]->name();

  auto result = std::make_unique<Molecule>();
  Molecule& product = *result;
  if (!_reactions[0].perform_reaction(reagents[0], &reagents[0]->embedding(), product)) {
    IWString error;
    error << "Initial reaction failed for '" << reagents[0]->name() << "'";
    return {Status::kReactionFailed, nullptr, error};
  }

  // Reagent-file count and reaction count are independent: every reaction must
  // run, including steps whose only reagents are embedded in the reaction.
  for (int i = 0; i < _number_reactions; ++i) {
    if (i > 0) {
      Substructure_Results sresults;
      const int nhits = _reactions[i].substructure_search(product, sresults);
      if (nhits == 0 || (nhits > 1 && !_options.take_first_match())) {
        IWString error;
        error << nhits << " hits to reaction " << i << " for intermediate '" << mname
              << "' " << product.smiles();
        return {Status::kReactionFailed, nullptr, error};
      }
      Molecule next_product;
      if (!_reactions[i].perform_reaction(&product, sresults.embedding(0),
                                          next_product)) {
        IWString error;
        error << "Reaction " << i << " failed for intermediate '" << mname << "'";
        return {Status::kReactionFailed, nullptr, error};
      }
      product = next_product;
    }

    if (_reactions[i].number_sidechains() == 0) {
      mname << _options.component_separator() << _reactions[i].name();
    } else {
      for (int j = 0; j < _reactions[i].number_sidechains(); ++j) {
        mname << _options.component_separator()
              << _reactions[i].sidechain(j)->reagent(0)->name();
      }
    }
  }

  product.set_name(mname);
  if (_options.remove_product_isotopes()) {
    product.transform_to_non_isotopic_form();
  }
  if (_options.reduce_products_to_largest_fragment()) {
    product.reduce_to_largest_fragment_carefully();
  }
  return {Status::kSuccess, std::move(result), IWString()};
}

bool
Generator::ready() const {
  return _impl->_ready;
}

int
Generator::number_reactions() const {
  return _impl->_number_reactions;
}

int
Generator::number_sidechains(int reaction) const {
  if (reaction < 0 || reaction >= _impl->_number_reactions) {
    return -1;
  }
  return _impl->_reactions[reaction].number_sidechains();
}

int
Generator::number_reagent_sets() const {
  return _impl->_number_reagent_sets;
}

int
Generator::number_reagents(int reagent_set) const {
  if (!_impl->_ready || reagent_set < 0 || reagent_set >= _impl->_number_reagent_sets) {
    return -1;
  }
  return _impl->_reagents[reagent_set].number_reagents();
}

const IWString&
Generator::last_error() const {
  return _impl->_last_error;
}

}  // namespace make_these_molecules
