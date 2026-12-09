// Build an internal link that respects the configured `base`, so the site
// works both on GitHub Pages (/pathsim-fusion/...) and at a domain root.
const base = import.meta.env.BASE_URL.replace(/\/$/, '');

export const url = (path = '') => `${base}/${path.replace(/^\//, '')}`;

export const REPO = 'https://github.com/pathsim/pathsim-fusion';
export const PATHVIEW = 'https://view.pathsim.org';
export const API_DOCS = 'https://docs.pathsim.org/fusion';
