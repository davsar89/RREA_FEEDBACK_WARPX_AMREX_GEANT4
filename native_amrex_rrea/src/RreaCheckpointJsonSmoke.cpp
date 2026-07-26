// Pins for the checkpoint JSON scanners in RreaCheckpointJson.H -- the
// SOLE parsers behind every fail-closed restart identity gate
// (ValidateCheckpointSidecars digest chain, ReadMetadata required-field
// and expected-literal checks).  They are substring scanners, not JSON
// parsers; the correctness pins cover well-formed sidecar content, and
// the labeled CHARACTERIZATION LOCKS freeze their known divergences from
// real JSON so a silent "fix" that changes restart gating trips a test.
// Every fixture below is hand-written with a hand-traced outcome; no
// golden was captured from the code under test.

#include "RreaCheckpointJson.H"

#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition, std::string const& message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void exercise_checkpoint_json()
{
    using rrea::warpx::json_escape;
    using rrea::warpx::json_has_key;
    using rrea::warpx::json_string_value;

    // --- Correctness pins on well-formed sidecar content ---
    std::string const meta =
        "{\n  \"schema\": \"rrea_checkpoint_v2\",\n"
        "  \"case_id\": \"e125_v5\",\n"
        "  \"rank_state_sha256\": \"0123abcd\"\n}\n";
    require(json_has_key(meta, "case_id")
                && json_string_value(meta, "case_id") == "e125_v5",
        "well-formed key lookup failed");
    require(!json_has_key(meta, "case"),
        "key lookup must not match a prefix of a longer key");
    require(json_string_value(meta, "absent") == std::string{},
        "absent key must yield the empty string");
    require(json_has_key("{\"k\"  :  \"v\"}", "k")
            && json_string_value("{\"k\"  :  \"v\"}", "k") == "v",
        "whitespace before the colon must be accepted");
    // Escape round trip for the two characters json_escape handles.
    std::string const tricky = "a\\b\"c";
    require(json_string_value(
                "{\"k\": \"" + json_escape(tricky) + "\"}", "k") == tricky,
        "escape/unescape round trip broke for backslash and quote");

    // --- Characterization locks (documented scanner limitations; a
    // --- behavior change here changes RESTART GATING -- do not "fix"
    // --- silently).  The quoted-key search only matches quote-DELIMITED
    // --- occurrences, so a decoy must be a whole string VALUE equal to
    // --- the key name, never a key name embedded mid-text.
    // (1) The key name as a lone VALUE, no real key present: has_key
    //     retries past the colon-less occurrence, finds nothing -> false.
    require(!json_has_key("{\"a\": \"case_id\"}", "case_id"),
        "has_key must reject a value-only occurrence");
    // (2) Decoy value followed by the real key: has_key retries to the
    //     real key; string_value, anchored at the FIRST occurrence, scans
    //     to the next ':' (the real key's) then the next '\"' -- and
    //     lands on the real value.  Accidental recovery, but recovery.
    std::string const decoy = "{\"a\": \"case_id\", \"case_id\": \"real\"}";
    require(json_has_key(decoy, "case_id")
                && json_string_value(decoy, "case_id") == "real",
        "decoy-then-key recovery changed");
    // (3) The divergence: with another pair BETWEEN the decoy and the
    //     real key, string_value's first ':' belongs to that pair and it
    //     returns ITS value ("junk") while has_key still says true.
    //     Callers comparing against expected literals abort on this
    //     (fail closed).  Hand-traced: match at value "case_id" -> next
    //     ':' is after "b" -> next '\"' opens "junk".
    std::string const twisted =
        "{\"a\": \"case_id\", \"b\": \"junk\", \"case_id\": \"real\"}";
    require(json_has_key(twisted, "case_id")
                && json_string_value(twisted, "case_id") == "junk",
        "has_key/string_value divergence on a decoyed stream changed");
    // (4) Truncated file: silently empty or a silent prefix, NEVER a
    //     throw.  This is the load-bearing hazard: a caller whose
    //     expected value is ALSO empty accepts a corrupt sidecar (see
    //     the ReadMetadata case_id comparison).
    require(json_string_value("{\"case_id\": \"tru", "case_id") == "tru",
        "unterminated string must yield the prefix silently");
    require(json_string_value("{\"case_id\"", "case_id") == std::string{},
        "key without colon/value must yield empty silently");
    // (5) json_escape passes raw control characters through -- the
    //     emitted JSON is invalid if a path contains a newline.
    require(json_escape("a\nb") == "a\nb",
        "json_escape control-character passthrough changed");
}

}  // namespace

int main()
{
    try {
        exercise_checkpoint_json();
    } catch (std::exception const& error) {
        std::cerr << "RREA checkpoint JSON smoke failed: " << error.what()
                  << '\n';
        return 1;
    }
    std::cout << "RREA checkpoint JSON smoke passed\n";
    return 0;
}
