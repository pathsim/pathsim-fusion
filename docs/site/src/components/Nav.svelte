<script lang="ts">
  import { tick } from 'svelte';
  import Header from '../lib/ui/Header.svelte';
  import Tooltip, { tooltip } from '../lib/ui/Tooltip.svelte';
  import { API_DOCS, PATHVIEW, REPO } from '../lib/url';

  let { pathname }: { pathname: string } = $props();
  const sections = [
    { slug: 'state-of-the-art', label: 'State of the art' },
    { slug: 'fuel-cycle', label: 'Fuel cycle' },
    { slug: 'balance-of-plant', label: 'Balance of plant' },
    { slug: 'studies', label: 'Studies' },
    { slug: 'references', label: 'References' }
  ];
  const links = [
    { href: 'https://pathsim.org/', icon: 'home', label: 'PathSim' },
    { href: API_DOCS, icon: 'book', label: 'Docs' },
    { href: PATHVIEW, icon: 'play', label: 'Editor' },
    { href: REPO, icon: 'github', label: 'GitHub' }
  ];
  // Keep the hydrated links relative, just like the static HTML and PDF links.
  let parts = $derived(pathname.split('/').filter(Boolean));
  let root = $derived('../'.repeat(parts.length) || './');
  let open = $state(false);
  let container: HTMLDivElement;
  let sectionsNav: HTMLElement;
  let trigger: HTMLElement | null;

  function close() {
    open = false;
    trigger?.focus();
  }

  async function toggle() {
    if (open) return close();
    trigger = container.querySelector('[aria-expanded]');
    open = true;
    await tick();
    sectionsNav.querySelector('a')?.focus();
  }
</script>

<svelte:window
  onkeydown={(event) => { if (open && event.key === 'Escape') close(); }}
  onclick={(event) => { if (!container.contains(event.target as Node)) open = false; }}
  onfocusin={(event) => { if (!container.contains(event.target as Node)) open = false; }}
/>

<Tooltip />
<div bind:this={container} class="masthead">
  <Header brand={{ href: root, label: 'Fusion', icon: 'atom' }}
    {links} onMenuClick={toggle} menuOpen={open}>
    <nav bind:this={sectionsNav} class:open aria-label="Sections">
      {#each sections as section}
        <a href={root + section.slug + '/'} aria-current={parts[0] === section.slug ? 'location' : undefined}
          use:tooltip={section.label}>{section.label}</a>
      {/each}
    </nav>
  </Header>
</div>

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
    nav {
      position: absolute;
      inset: 100% 0 auto;
      max-height: calc(100dvh - var(--header-height));
      overflow: auto;
      background: var(--surface-raised);
      box-shadow: var(--shadow-md);
      padding: var(--space-sm);
      flex-direction: column;
    }

    nav:not(.open) { display: none; }
    a {
      flex-shrink: 0;
      height: var(--header-height);
      border-radius: var(--radius-sm);
    }
  }
</style>
