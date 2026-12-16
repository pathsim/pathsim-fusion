<script lang="ts">
  import Drawer from '../lib/ui/Drawer.svelte';
  import Sidebar from '../lib/ui/Sidebar.svelte';
  import type { navigation } from '../lib/navigation';
  import Header from '../lib/ui/Header.svelte';
  import Tooltip, { tooltip } from '../lib/ui/Tooltip.svelte';
  import { API_DOCS, PATHVIEW, REPO } from '../lib/url';

  let { root, sections, active, groups }: ReturnType<typeof navigation> = $props();
  const links = [
    { href: 'https://pathsim.org/', icon: 'home', label: 'PathSim' },
    { href: API_DOCS, icon: 'book', label: 'Docs' },
    { href: PATHVIEW, icon: 'play', label: 'Editor' },
    { href: REPO, icon: 'github', label: 'GitHub' }
  ];
  // The drawer combines the header and sidebar without repeating overview links.
  let drawer = $derived([
    { items: sections },
    ...groups.map(({ title, items }) => ({
      title, items: items.filter((item) => !sections.some((section) => section.href === item.href)),
    })).filter((group) => group.items.length),
  ]);
  let open = $state(false);
</script>

<svelte:window onresize={() => { if (window.matchMedia('(min-width: 769px)').matches) open = false; }} />

<Tooltip />
<div class="masthead">
  <Header brand={{ href: root, label: 'Fusion', icon: 'atom' }}
    {links} onMenuClick={() => open = true} menuOpen={open}>
    <nav aria-label="Sections">
      {#each sections as section}
        <a href={section.href} aria-current={active?.href === section.href ? 'location' : undefined}
          use:tooltip={section.label}>{section.label}</a>
      {/each}
    </nav>
  </Header>
</div>

{#if open}
  <Drawer title="Navigation" onClose={() => open = false}>
    <Sidebar label="Navigation" groups={drawer} />
  </Drawer>
{/if}

<style>
  .masthead {
    position: sticky;
    top: 0;
    z-index: var(--z-sticky);
  }

  nav {
    display: flex;
    gap: var(--space-xs);
  }

  a {
    display: flex;
    align-items: center;
    font-size: var(--font-base);
    font-weight: 500;
    padding-inline: var(--space-sm);
    height: var(--space-xl);
    color: var(--text-muted);
    background: var(--surface);
    border: var(--rule-hair) solid var(--border);
    border-radius: var(--radius-lg);
    white-space: nowrap;
    text-decoration: none;
  }

  a:hover {
    color: var(--text);
    background: var(--surface-hover);
    border-color: var(--border-focus);
  }

  a[aria-current] {
    color: var(--link);
    border-color: var(--accent);
    background: var(--accent-bg);
  }

  @media (max-width: 768px) {
    nav { display: none; }
  }
</style>
