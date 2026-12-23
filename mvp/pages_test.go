package main

import (
	"io/fs"
	"net/http"
	"net/http/httptest"
	"strings"
	"testing"
)

// What was published stays published: a page, an endpoint or a glossary
// anchor may disappear only by an explicit decision of the founder, together
// with its line here.
func TestPublishedPagesStay(t *testing.T) {
	static, err := fs.Sub(embeddedStatic, "static")
	if err != nil {
		t.Fatal(err)
	}
	mux := newMux(static, "off")
	get := func(path string) (int, string) {
		w := httptest.NewRecorder()
		mux.ServeHTTP(w, httptest.NewRequest(http.MethodGet, path, nil))
		return w.Code, w.Body.String()
	}
	for path, want := range map[string]string{
		"/":            "The control system for breeding",
		"/ru":          "BreedOS",
		"/es":          "BreedOS",
		"/uz":          "BreedOS",
		"/demo":        `id="syntheticsCard"`,
		"/datasets":    "BreedOS",
		"/promptbio":   "Prompt Genome Mapper",
		"/api/version": breedosVersion,
	} {
		if code, body := get(path); code != http.StatusOK || !strings.Contains(body, want) {
			t.Errorf("%s: status %d, %q expected in the page", path, code, want)
		}
	}
	for _, path := range []string{
		"/api/promptbio/map",
		"/api/promptbio/diff",
		"/api/promptbio/simulate",
		"/api/promptbio/evolve",
		"/api/promptbio/epistemology/plan",
		"/api/promptbio/epistemology/gate",
		"/api/promptbio/epistemology/update",
		"/api/promptbio/eval/run",
		"/api/promptbio/eval/regression",
		"/api/promptbio/organism/build",
		"/api/promptbio/organism/validate",
		"/api/promptbio/organism/catalogues",
		"/api/promptbio/pattern-select",
		"/api/promptbio/pattern-compose",
		"/api/promptbio/anti-patterns",
		"/api/promptbio/patterns",
	} {
		if code, _ := get(path); code == http.StatusNotFound {
			t.Errorf("%s is gone", path)
		}
	}
	_, theory := get("/theory")
	for _, id := range []string{"cycle", "quantities", "strategies", "checks", "limits", "breeding-sources", "prompts", "mapping", "modules", "glossary", "sources"} {
		if !strings.Contains(theory, `id="`+id+`"`) {
			t.Errorf("/theory has lost the section %q", id)
		}
	}
	if n := strings.Count(theory, `id="term-`); n < 38 {
		t.Errorf("/theory has %d glossary terms, 38 were published", n)
	}
}
