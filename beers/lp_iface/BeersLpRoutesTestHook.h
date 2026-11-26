// A hook for tests only: called by BeersLpRoutes::solve after it has taken
// its start time, before any route sees the request, so a test can make
// the routes spend wall time (and then leave or answer the request as
// they would). nullptr (the default) calls nothing. Not an option; no
// solver code sets it.
// Available under the MIT License; see LICENSE.
#ifndef LP_IFACE_BEERS_LP_ROUTES_TEST_HOOK_H_
#define LP_IFACE_BEERS_LP_ROUTES_TEST_HOOK_H_

using BeersLpRoutesTestHook = void (*)();

// Installs `hook` for every routes instance of the process and returns
// the previous one.
BeersLpRoutesTestHook setBeersLpRoutesTestHook(BeersLpRoutesTestHook hook);

#endif  // LP_IFACE_BEERS_LP_ROUTES_TEST_HOOK_H_
