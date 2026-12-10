// Build an internal link from the site root. The build rewrites it relative to
// the page (src/lib/relative-links.mjs), so the site works at any address.
const base = import.meta.env.BASE_URL.replace(/\/$/, '');

export const url = (path = '') => `${base}/${path.replace(/^\//, '')}`;

export const REPO = 'https://github.com/pathsim/pathsim-fusion';
export const PATHVIEW = 'https://view.pathsim.org';
export const API_DOCS = 'https://docs.pathsim.org/fusion';

// A model file of public/models/, opened in PathView. PathView fetches the
// file from the repository, so a new model opens once it is on master.
export const pathviewModel = (name: string) =>
  `${PATHVIEW}/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/${name}.pvm`;

// The PDFs printed from the site by scripts/pdf.sh.
export const PDF_COMPONENTS = url('downloads/pathsim-fusion-component-reference.pdf');
export const PDF_STATE_OF_THE_ART = url('downloads/pathsim-fusion-state-of-the-art.pdf');
