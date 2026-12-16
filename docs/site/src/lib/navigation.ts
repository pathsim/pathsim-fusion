import type { SidebarGroup } from './ui/Sidebar.svelte';
import { collection, fuelCycleGroups } from './content';

export function navigation(pathname: string) {
  const parts = pathname.split('/').filter(Boolean);
  const [section] = parts;
  const page = parts.join('/');
  // Hydrated links must work from subdirectories as well as the site root.
  const root = '../'.repeat(parts.length) || './';
  const link = (path: string, label: string, icon?: string) => ({
    label, icon, href: root + path + '/', current: page === path,
  });
  const studies = link('studies', 'Studies', 'bar-chart');
  const references = link('references', 'References', 'list');
  const sections = [
    link('state-of-the-art', 'State of the art', 'book'),
    link('fuel-cycle', 'Fuel cycle', 'atom'),
    link('balance-of-plant', 'Balance of plant', 'layers'),
    studies, references,
  ];
  const active = sections.find((item) => item.href === root + section + '/');
  const groups: SidebarGroup[] = [];
  if (section === 'fuel-cycle' || section === 'balance-of-plant') {
    const components = (group?: { from: number; to: number }) => collection(section, group)
      .map(({ data, slug }) => link(section + '/' + slug, data.cardTitle ?? data.title));
    groups.push({ items: [link(section, 'Overview', 'grid')] });
    if (section === 'fuel-cycle') {
      for (const group of fuelCycleGroups) {
        groups.push({ title: group.title, items: components(group) });
      }
    } else {
      groups.push({ title: 'Components', items: components() });
    }
  } else if (section === 'state-of-the-art') {
    groups.push({ items: [
      link(section, 'Survey', 'book'),
      link(section + '/papers', 'Paper lists', 'list'),
      link(section + '/code-availability', 'Code and data availability', 'braces'),
    ] });
  } else if (section) {
    groups.push({ items: [
      studies, references,
      link('verification', 'Verification', 'check'),
    ] });
  }
  return { root, sections, active, groups };
}
