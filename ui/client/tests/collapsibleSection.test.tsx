import { cleanup, fireEvent, render, screen } from '@testing-library/react';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { CollapsibleSection } from '../src/components/project/CollapsibleSection';

const TITLE = 'Things';
const BODY = 'the body';

const renderSection = (onAction: () => void) => {
  render(
    <CollapsibleSection title={TITLE} actions={<button onClick={onAction}>act</button>}>
      <div>{BODY}</div>
    </CollapsibleSection>,
  );
};

afterEach(() => {
  cleanup();
});

describe('CollapsibleSection', () => {
  it('starts folded', () => {
    renderSection(() => {});
    expect(screen.queryByText(BODY)).toBeNull();
    expect(screen.getByRole('button', { name: `Expand ${TITLE}` }).getAttribute('aria-expanded')).toBe('false');
  });

  it('the chevron opens and closes it', async () => {
    renderSection(() => {});
    fireEvent.click(screen.getByRole('button', { name: `Expand ${TITLE}` }));
    expect(screen.getByText(BODY)).toBeTruthy();
    const collapse = screen.getByRole('button', { name: `Collapse ${TITLE}` });
    expect(collapse.getAttribute('aria-expanded')).toBe('true');
    fireEvent.click(collapse);
    await screen.findByRole('button', { name: `Expand ${TITLE}` });
    await vi.waitFor(() => {
      expect(screen.queryByText(BODY)).toBeNull();
    });
  });

  it('the title opens it', () => {
    renderSection(() => {});
    fireEvent.click(screen.getByText(TITLE));
    expect(screen.getByText(BODY)).toBeTruthy();
  });

  it('an action click does not toggle', () => {
    const onAction = vi.fn();
    renderSection(onAction);
    fireEvent.click(screen.getByRole('button', { name: 'act' }));
    expect(onAction).toHaveBeenCalledTimes(1);
    expect(screen.queryByText(BODY)).toBeNull();
  });
});
