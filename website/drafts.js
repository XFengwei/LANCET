const dialog = document.querySelector('#draft-access');
const form = dialog.querySelector('form');
const password = form.elements.password;
const welcome = dialog.querySelector('.draft-welcome');
const link = welcome.querySelector('a');
const feedback = dialog.querySelector('[role="alert"]');
const submit = form.querySelector('button');
let selected;

for (const button of document.querySelectorAll('[data-draft]')) {
  button.addEventListener('click', () => {
    selected = button.dataset.draft;
    dialog.querySelector('h3').textContent = button.closest('article').querySelector('h3').textContent;
    dialog.showModal();
    password.focus();
  });
}

dialog.querySelector('.draft-close').addEventListener('click', () => dialog.close());
dialog.addEventListener('close', () => {
  selected = null;
  form.reset();
  form.hidden = false;
  submit.disabled = false;
  feedback.textContent = '';
  welcome.hidden = true;
  link.removeAttribute('href');
});

async function unlock(data, value) {
  const bytes = Uint8Array.from(atob(data), c => c.charCodeAt(0));
  const material = await crypto.subtle.importKey(
    'raw', new TextEncoder().encode(value), 'PBKDF2', false, ['deriveKey']
  );
  const key = await crypto.subtle.deriveKey(
    { name: 'PBKDF2', salt: bytes.slice(0, 16), iterations: 600000, hash: 'SHA-256' },
    material, { name: 'AES-GCM', length: 256 }, false, ['decrypt']
  );
  const result = await crypto.subtle.decrypt(
    { name: 'AES-GCM', iv: bytes.slice(16, 28) }, key, bytes.slice(28)
  );
  return new TextDecoder().decode(result);
}

form.addEventListener('submit', async event => {
  event.preventDefault();
  const draft = selected;
  submit.disabled = true;
  feedback.textContent = '';
  try {
    const url = await unlock(draft, password.value);
    if (!dialog.open || selected !== draft) return;
    link.href = url;
    form.reset();
    form.hidden = true;
    welcome.hidden = false;
    link.focus();
  } catch {
    if (!dialog.open || selected !== draft) return;
    feedback.textContent = 'Could not unlock this draft. Check the password and try again.';
    password.select();
  } finally {
    submit.disabled = false;
  }
});
