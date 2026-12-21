import assert from 'node:assert/strict';
import test from 'node:test';
import { referenceKey, referenceParts } from '../src/lib/references.mjs';

test('a citation keeps parentheses inside a DOI and punctuation outside it', () => {
  const first = '10.1016/0022-3115(84)90061-8';
  const second = '10.1016/0022-3115(84)90295-2';
  const text = `Two papers (https://doi.org/${first}, https://doi.org/${second}).`;
  const parts = referenceParts(text);
  assert.equal(parts.map((part) => part.href ?? part.text).join(''), text);
  assert.deepEqual(parts.filter((part) => part.href).map((part) => part.href),
    [`https://doi.org/${first}`, `https://doi.org/${second}`]);
  assert.notEqual(referenceKey({ text: `https://doi.org/${first}` }),
    referenceKey({ text: `https://doi.org/${second}` }));
});
