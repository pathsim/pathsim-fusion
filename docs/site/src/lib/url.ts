// Build an internal link from the site root. The build rewrites it relative to
// the page (src/lib/relative-links.mjs), so the site works at any address.
const base = import.meta.env.BASE_URL.replace(/\/$/, '');

export const url = (path = '') => `${base}/${path.replace(/^\//, '')}`;

export const REPO = 'https://github.com/pathsim/pathsim-fusion';
export const PATHVIEW = 'https://view.pathsim.org';
export const DOCS = 'https://docs.pathsim.org/fusion';
export const API_DOCS = `${DOCS}/api`;
export const EXAMPLES = `${DOCS}/examples`;

// A model file of public/models/, opened in PathView. PathView fetches the
// file from the repository, so a new model opens once it is on master.
export const pathviewModel = (name: string) =>
  `${PATHVIEW}/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/${name}.pvm`;

// The PDFs printed from the site by scripts/pdf.sh.
export const PDF_COMPONENTS = {
  href: url('downloads/pathsim-fusion-component-reference.pdf'),
  title: 'Component reference',
  description: 'Download all fuel cycle and balance of plant components as one PDF',
};
export const PDF_STATE_OF_THE_ART = {
  href: url('downloads/pathsim-fusion-state-of-the-art.pdf'),
  title: 'State of the art',
  description: 'Download the survey and paper lists as one PDF',
};
